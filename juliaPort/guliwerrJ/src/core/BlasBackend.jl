# =========================================================================================
# BlasBackend.jl -- which BLAS/LAPACK library the port's dense linear algebra runs on.
# No MATLAB analogue: MATLAB ships its own MKL/Accelerate build and does
# not expose the choice.
#
# Julia's `LinearAlgebra` calls BLAS/LAPACK through libblastrampoline (LBT), a dispatch table
# that can be pointed at any conforming library at run time. Julia's default is OpenBLAS.
# On macOS GuliwerrJ points LBT at Apple's Accelerate framework when it loads (its
# `$NEWLAPACK` symbols, LP64 and ILP64, macOS >= 13.4). The forwarding keeps OpenBLAS
# underneath (`clear = false`), so a routine Accelerate lacks (e.g. `?gemmt`) still falls
# through to OpenBLAS. Measured gain: the Hermitian eigensolvers 1.3-2x. Everything
# that goes through LBT -- `eigen`, `cholesky`, `mul!`, and the hand-written `zhegst`
# `ccall` in RitzSolver.jl -- follows the switch; nothing else in the package changes.
#
# Intel CPUs (Linux, Windows): when MKL.jl is installed in the user's environment, GuliwerrJ
# loads it (`Base.require`, from `__init__`); MKL.jl's own `__init__` forwards LBT to MKL
# (LP64 + ILP64, threading layer). MKL.jl is NOT a dependency, not even a weak one: it is a
# large download, useless on Apple silicon, and slower than OpenBLAS on AMD (measured:
# 44-core Xeon 1.04-1.33x faster than the fixed OpenBLAS; Ryzen 9950X3D 0.7-1.06x, MKL's generic
# path). So installing MKL.jl is the user's opt-in, and the CPU decides. AMD and other CPUs keep
# OpenBLAS unless forced (`GULIWERRJ_BLAS=mkl`). MKL loaded by the user before or after GuliwerrJ
# is seen too: `blasBackend()` re-reads LBT's forwarding.
#
# Opt-out: environment variable `GULIWERRJ_BLAS=openblas`, read when GuliwerrJ loads, skips
# the forwarding -- for debugging and for regression comparison. Results differ between the
# backends at round-off level only (eigenvalues ~1e-11 relative). `GULIWERRJ_BLAS=mkl` forces
# MKL on any non-Apple CPU (comparisons on AMD).
#
# WHY NOT AppleAccelerate.jl (the obvious package, which does the same two `lbt_forward`
# calls in its `__init__`): its AbstractFFTs extension, active whenever FFTW is loaded,
# adds `plan_fft`/`plan_bfft` methods for `Array{ComplexF64}` that are more specific than
# FFTW's and accept power-of-2 lengths only. Loading it made `FFTW.fft` of a length-6 complex
# vector throw "vDSP FFT requires power-of-2 dimensions" for the whole session -- GuliwerrJ's
# own SawSpectrum (length 2987) and any FFT in the user's scripts. Forwarding LBT here
# directly gives the same BLAS/LAPACK behaviour without that side effect.
#
# THREAD CONTROL -- measured, not assumed:
# - `BLAS.set_num_threads` goes through LBT, which knows OpenBLAS's thread setter but NOT
#   Accelerate's: after `BLAS.set_num_threads(1)` Accelerate still reported 12 threads.
# - Accelerate's own switch (`BLASSetThreading`, macOS >= 15) is a single/multi toggle that
#   acts on the CALLING OS THREAD only: set to single on the main thread, a 3000x3000 `dgemm`
#   there took 0.142 s against 0.063 s, while the same `dgemm` on another Julia thread still
#   ran multi-threaded (0.072 s) and reported 12 threads.
# So pinning BLAS around a threaded loop needs two parts: `with_blas_threads` (OpenBLAS + the
# calling thread's Accelerate mode) around the loop, and `with_task_blas_single` inside each
# task's body, which sets and restores the Accelerate mode of the thread the task runs on.
# - MKL: LBT knows only MKL's BLAS-DOMAIN setter (`MKL_Domain_Set_Num_Threads`), so
#   `BLAS.set_num_threads(1)` leaves MKL's LAPACK (the eigensolvers, most of the time) on its
#   own pool -- the oversubscription seen as jNUM6/MKLW (0.25-0.45x). MKL's count is
#   process-wide (not per OS thread), so `with_blas_threads` also calls `MKL_Set_Num_Threads`
#   (all domains) directly. Processes whose BLAS was already at one thread before the switch
#   (Distributed workers, through `disable_library_threading`), and workers where the user
#   loaded MKL first, get MKL pinned to 1 when it loads, unless `MKL_NUM_THREADS` is set; a
#   worker started with `enable_threaded_blas = true` keeps MKL's default.
# =========================================================================================

using LinearAlgebra: BLAS
using Base.Libc.Libdl: dlopen_e, dlsym_e

"""
Environment variable read at load time: `openblas` opts out of Apple Accelerate (macOS) and of
MKL (Intel); `mkl` forces MKL on any non-Apple CPU when MKL.jl is installed.
"""
const BLAS_ENV_VAR = "GULIWERRJ_BLAS"

const _LIBACCELERATE = "/System/Library/Frameworks/Accelerate.framework/Accelerate"
const _BLAS_BACKEND = Ref(:openblas)
# true only when Accelerate is the active backend AND it has the threading API (macOS >= 15)
const _ACCEL_THREAD_API = Ref(false)
const _ACCEL_MULTI_THREADED  = Cint(0)   # vecLib thread_api.h: BLAS_THREADING_MULTI_THREADED
const _ACCEL_SINGLE_THREADED = Cint(1)   #                      BLAS_THREADING_SINGLE_THREADED

"MKL.jl's package UUID (the wrapper that forwards LBT to MKL_jll's `libmkl_rt`)."
const _MKL_UUID = Base.UUID("33e6dc65-8f57-5167-99aa-e5a354878fb2")
const _MKL_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)   # dlopen handle of the forwarded libmkl_rt
const _UNPINNED_WARNED = Threads.Atomic{Bool}(false)  # MKLW warning: once per process (atomic: threads)

"""
    blasBackend() -> Symbol

The BLAS/LAPACK library GuliwerrJ's dense linear algebra runs on in this process:
`:accelerate` (Apple Accelerate, the default on macOS 13.4+), `:mkl` (Intel MKL: the default
on Intel CPUs when MKL.jl is installed in your environment, or MKL.jl loaded by you), or
`:openblas` (everything else, or the opt-out `ENV["GULIWERRJ_BLAS"] = "openblas"` set before
`using GuliwerrJ`). Results agree to round-off (~1e-11 relative on eigenvalues), not bitwise.
"""
function blasBackend()
    b = _BLAS_BACKEND[]
    b === :openblas && _mkl_forwarded() && return :mkl   # MKL.jl loaded after GuliwerrJ
    return b
end

_accelerate_forwarded() =
    any(l -> occursin("Accelerate", l.libname), BLAS.get_config().loaded_libs)

"libblastrampoline forwards to MKL (`libmkl_rt`), whoever loaded it."
_mkl_forwarded() =
    any(l -> occursin("mkl", lowercase(basename(l.libname))), BLAS.get_config().loaded_libs)

# -----------------------------------------------------------------------------------------
# Choice of library -- pure functions (tested on any machine, no MKL needed)
# -----------------------------------------------------------------------------------------

"""
    _cpu_vendor(model::AbstractString) -> Symbol

`:intel`, `:amd`, `:apple` or `:other` from a CPU model string (`Sys.cpu_info()[1].model`:
Linux `/proc/cpuinfo`, Windows registry, macOS sysctl).
"""
function _cpu_vendor(model::AbstractString)
    m = lowercase(model)
    occursin("intel", m) && return :intel
    (occursin("amd", m) || occursin("ryzen", m) || occursin("epyc", m)) && return :amd
    occursin("apple", m) && return :apple
    return :other
end
_cpu_vendor() = try
    _cpu_vendor(Sys.cpu_info()[1].model)
catch
    :other
end

"""
    _choose_blas(; isapple, vendor, mklInstalled, mklLoaded, req) -> (backend, warning)

Pure decision. `backend` is `:accelerate` (macOS; the forwarding may still fail later),
`:mkl` (use MKL: load MKL.jl unless `mklLoaded`) or `:openblas`; `warning` is a message or
`nothing`. `req` is the raw value of `GULIWERRJ_BLAS`. MKL is chosen automatically only on
Intel with MKL.jl installed; `req = "mkl"` forces it on any non-Apple CPU; MKL already
forwarded by another package stays (it cannot be undone without its own opt-out).
"""
function _choose_blas(; isapple::Bool, vendor::Symbol, mklInstalled::Bool,
                        mklLoaded::Bool, req::AbstractString)
    r = lowercase(strip(req))
    warn = nothing
    if !(r in ("", "accelerate", "openblas", "mkl"))
        warn = "$BLAS_ENV_VAR='$req' not recognised (use 'openblas', 'mkl' or " *
               "'accelerate'); using the default."
        r = ""
    end
    if isapple
        if r == "mkl"
            warn = "$BLAS_ENV_VAR=mkl: MKL is not used on macOS; using the default " *
                   "(Apple Accelerate)."
            r = ""
        end
        return (r == "openblas" ? :openblas : :accelerate), warn
    end
    if r == "accelerate"
        warn = "$BLAS_ENV_VAR=accelerate: Apple Accelerate exists only on macOS; using the default."
        r = ""
    end
    if mklLoaded
        r == "openblas" &&
            return :mkl, "$BLAS_ENV_VAR=openblas, but MKL was already forwarded by another " *
                         "package (MKL.jl); it stays active."
        return :mkl, warn
    end
    r == "openblas" && return :openblas, warn
    if r == "mkl"
        mklInstalled && return :mkl, warn
        return :openblas, "$BLAS_ENV_VAR=mkl, but MKL.jl is not installed in this " *
                          "environment (`import Pkg; Pkg.add(\"MKL\")`); BLAS/LAPACK stay on OpenBLAS."
    end
    return ((vendor === :intel && mklInstalled) ? :mkl : :openblas), warn
end

"""
    _mkl_pin_at_switch(; isWorker, prevThreads, envSet, mklPreloaded) -> Union{Nothing,Int}

Pure decision: the thread count to give MKL right after it is forwarded, or `nothing` to leave
MKL's own default. 1 when BLAS already ran on one thread before the switch (`prevThreads == 1`:
Distributed's `disable_library_threading` in a worker, or `OPENBLAS_NUM_THREADS=1`), so the
process keeps the single-threaded BLAS it asked for; a worker started with
`addprocs(...; enable_threaded_blas = true)` has more and keeps MKL's default. Also 1 in a worker
where MKL was loaded before GuliwerrJ (`mklPreloaded`): Distributed's pin then went to OpenBLAS,
and `prevThreads` is already MKL's own default, so it cannot tell. An explicit `MKL_NUM_THREADS`
(`envSet`) always wins.
"""
_mkl_pin_at_switch(; isWorker::Bool, prevThreads::Integer, envSet::Bool, mklPreloaded::Bool) =
    envSet ? nothing : ((prevThreads == 1 || (isWorker && mklPreloaded)) ? 1 : nothing)

"""
    _unpinned_warning(lib, libThreads, ompSet) -> Union{Nothing,String}

Pure decision for the MKLW warning, checked inside `with_blas_threads(1)`: `lib` is
`:openblas`, `:accelerate`, `:mkl` or `:other` (AOCL, BLIS, ...: libraries GuliwerrJ does not
pin), `libThreads` the library's own thread count after the pin (`nothing` if unknown),
`ompSet` whether `OMP_NUM_THREADS` or `BLIS_NUM_THREADS` is set.
"""
function _unpinned_warning(lib::Symbol, libThreads, ompSet::Bool)
    if lib === :mkl && libThreads isa Integer && libThreads > 1
        return "GuliwerrJ could not pin MKL to one thread (it reports $libThreads), so " *
               "parallel runs oversubscribe the cores. Set MKL_NUM_THREADS=1 before starting " *
               "Julia (and in `addprocs(...; env = [\"MKL_NUM_THREADS\" => \"1\"])`); pitfallsJ.md jNUM6."
    elseif lib === :other && !ompSet
        return "the active BLAS/LAPACK library is neither OpenBLAS, Accelerate nor MKL, and " *
               "GuliwerrJ cannot pin its threads, so parallel runs may oversubscribe the cores. " *
               "Set OMP_NUM_THREADS=1 and BLIS_NUM_THREADS=1 before starting Julia (also for " *
               "workers); pitfallsJ.md jNUM6."
    end
    return nothing
end

# -----------------------------------------------------------------------------------------
# MKL: loading and threads
# -----------------------------------------------------------------------------------------

"MKL.jl is resolvable in the active environment stack (installed, not necessarily loaded)."
function _mkl_installed()
    try
        pkg = Base.identify_package("MKL")
        return pkg !== nothing && pkg.uuid == _MKL_UUID
    catch
        return false
    end
end

"Load MKL.jl (its `__init__` forwards LBT). A reason string when MKL is not active after it."
function _load_mkl!()
    pkg = Base.identify_package("MKL")
    (pkg === nothing || pkg.uuid != _MKL_UUID) && return "MKL.jl not found"
    try
        Base.require(pkg)
    catch e
        return "loading MKL.jl failed: " * sprint(showerror, e)
    end
    _mkl_forwarded() ||
        return "MKL.jl loaded, but libblastrampoline does not forward to MKL " *
               "(MKL_jll not available on this platform?)"
    return nothing
end

"dlopen handle of the forwarded libmkl_rt (`C_NULL` when MKL is not forwarded)."
function _mkl_lib()
    _MKL_HANDLE[] != C_NULL && return _MKL_HANDLE[]
    for l in BLAS.get_config().loaded_libs
        occursin("mkl", lowercase(basename(l.libname))) || continue
        h = dlopen_e(l.libname)
        (h == C_NULL || dlsym_e(h, "MKL_Set_Num_Threads") == C_NULL) && continue
        _MKL_HANDLE[] = h
        return h
    end
    return C_NULL
end

"MKL's own thread count (all domains); `nothing` when MKL is not forwarded."
function _mkl_get_threads()
    h = _mkl_lib()
    h == C_NULL && return nothing
    return Int(ccall(dlsym_e(h, "MKL_Get_Max_Threads"), Cint, ()))
end

"Set MKL's thread count for all domains (BLAS and LAPACK); no-op when MKL is not forwarded."
function _mkl_set_threads!(n::Integer)
    h = _mkl_lib()
    h == C_NULL && return nothing
    ccall(dlsym_e(h, "MKL_Set_Num_Threads"), Cvoid, (Cint,), n)
    return nothing
end

"Which library runs BLAS/LAPACK now: `:accelerate`, `:mkl`, `:openblas` or `:other`."
function _blas_lib_kind()
    b = blasBackend()
    b === :openblas && !_openblas_active() && return :other
    return b
end

"""
    _lib_num_threads() -> Union{Int,Nothing}

The active library's OWN thread count: MKL's `MKL_Get_Max_Threads` (all domains), otherwise
`BLAS.get_num_threads()` (what LBT reports). For checks, not for users.
"""
_lib_num_threads() = blasBackend() === :mkl ? _mkl_get_threads() : BLAS.get_num_threads()

"One warning per process when a `with_blas_threads(1)` pin did not reach the library (MKLW)."
function _check_pinned_once()
    _UNPINNED_WARNED[] && return nothing
    lib = _blas_lib_kind()
    (lib === :openblas || lib === :accelerate) && return nothing
    msg = _unpinned_warning(lib, _lib_num_threads(),
                            haskey(ENV, "OMP_NUM_THREADS") || haskey(ENV, "BLIS_NUM_THREADS"))
    msg === nothing && return nothing
    Threads.atomic_xchg!(_UNPINNED_WARNED, true) && return nothing
    @warn "GuliwerrJ: " * msg
    return nothing
end

"Non-Apple part of `_init_blas_backend!`: OpenBLAS, or MKL on Intel when MKL.jl is installed."
function _init_blas_nonapple!(req::AbstractString)
    prevThreads = BLAS.get_num_threads()          # before any switch (OpenBLAS's count)
    loaded = _mkl_forwarded()
    choice, warn = _choose_blas(; isapple = false, vendor = _cpu_vendor(),
                                mklInstalled = !loaded && _mkl_installed(),
                                mklLoaded = loaded, req = req)
    warn === nothing || @warn "GuliwerrJ: " * warn
    if choice === :mkl && !loaded
        if ccall(:jl_generating_output, Cint, ()) == 1
            choice = :openblas                    # precompiling a dependent: never load MKL here
        else
            why = _load_mkl!()
            if why !== nothing
                @warn "GuliwerrJ: MKL not used ($why); BLAS/LAPACK stay on OpenBLAS."
                choice = :openblas
            end
        end
    end
    _BLAS_BACKEND[] = choice
    if choice === :mkl
        pin = _mkl_pin_at_switch(; isWorker = Base.JLOptions().worker != 0,
                                 prevThreads = prevThreads,
                                 envSet = haskey(ENV, "MKL_NUM_THREADS"),
                                 mklPreloaded = loaded)
        if pin !== nothing
            BLAS.set_num_threads(pin)              # MKL's BLAS domain, through LBT
            _mkl_set_threads!(pin)                 # all domains (LAPACK too)
        end
    end
    return choice
end

"macOS product version from the system plist (`nothing` if it cannot be read)."
function _macos_version()
    try
        txt = read("/System/Library/CoreServices/SystemVersion.plist", String)
        m = match(r"<key>ProductVersion</key>\s*<string>([\d.]+)</string>", txt)
        return m === nothing ? nothing : VersionNumber(m.captures[1])
    catch
        return nothing
    end
end

"""
Point LBT at Accelerate (LP64 + ILP64 `\$NEWLAPACK` symbols, OpenBLAS kept as fallback).
Returns a reason string when it cannot, `nothing` on success. macOS 13.4 is the floor
because 13.3's first `\$NEWLAPACK` release had a `dsptrf` bug (as AppleAccelerate.jl).
"""
function _forward_accelerate!()
    v = _macos_version()
    (v === nothing || v < v"13.4") && return "macOS $(something(v, "unknown")) (needs 13.4+)"
    h = dlopen_e(_LIBACCELERATE)
    h == C_NULL && return "the Accelerate framework could not be opened"
    dlsym_e(h, "dgemm\$NEWLAPACK\$ILP64") == C_NULL && return "no ILP64 \$NEWLAPACK symbols"
    BLAS.lbt_forward(_LIBACCELERATE; clear = false, suffix_hint = "\x1a\$NEWLAPACK")
    BLAS.lbt_forward(_LIBACCELERATE; clear = false, suffix_hint = "\x1a\$NEWLAPACK\$ILP64")
    _accelerate_forwarded() || return "libblastrampoline did not accept the forwarding"
    return nothing
end

"Accelerate's per-thread single/multi switch exists (macOS >= 15)."
function _accel_has_threading_api()
    h = dlopen_e(_LIBACCELERATE)
    return h != C_NULL && dlsym_e(h, "BLASSetThreading") != C_NULL &&
           dlsym_e(h, "BLASGetThreading") != C_NULL
end

"Called from `CoreTypes.__init__`: settle the backend once per process."
function _init_blas_backend!()
    req = get(ENV, BLAS_ENV_VAR, "")
    @static if Sys.isapple()
        choice, warn = _choose_blas(; isapple = true, vendor = :apple, mklInstalled = false,
                                    mklLoaded = false, req = req)
        warn === nothing || @warn "GuliwerrJ: " * warn
        if choice === :openblas
            if _accelerate_forwarded()   # another package (e.g. AppleAccelerate.jl) did it
                @warn "GuliwerrJ: $BLAS_ENV_VAR=openblas, but Apple Accelerate was already " *
                      "forwarded by another package; it stays active."
                _BLAS_BACKEND[] = :accelerate
                _ACCEL_THREAD_API[] = _accel_has_threading_api()
            else
                _BLAS_BACKEND[] = :openblas
            end
            return _BLAS_BACKEND[]
        end
        why = _accelerate_forwarded() ? nothing : _forward_accelerate!()  # idempotent
        if why === nothing
            _BLAS_BACKEND[] = :accelerate
            _ACCEL_THREAD_API[] = _accel_has_threading_api()
            _ACCEL_THREAD_API[] ||
                @warn "GuliwerrJ: Apple Accelerate is active, but this macOS has no " *
                      "Accelerate threading API (needs 15+), so threaded sweeps cannot pin " *
                      "its BLAS to one thread. Set $BLAS_ENV_VAR=openblas if they run slowly."
        else
            @warn "GuliwerrJ: Apple Accelerate not used ($why); BLAS/LAPACK stay on OpenBLAS."
            _BLAS_BACKEND[] = :openblas
        end
    else
        _init_blas_nonapple!(req)
    end
    return _BLAS_BACKEND[]
end

_accel_get_threading() = ccall((:BLASGetThreading, _LIBACCELERATE), Cint, ())
_accel_set_threading(mode::Cint) =
    ccall((:BLASSetThreading, _LIBACCELERATE), Cint, (Cint,), mode)

"Run `f()` with the calling OS thread's Accelerate BLAS single- (`n == 1`) or multi-threaded."
function _with_accel_threads(f, n::Integer)
    (_ACCEL_THREAD_API[] && _BLAS_BACKEND[] === :accelerate) || return f()
    want = n == 1 ? _ACCEL_SINGLE_THREADED : _ACCEL_MULTI_THREADED
    previous = _accel_get_threading()
    previous == want && return f()
    _accel_set_threading(want)
    try
        return f()
    finally
        _accel_set_threading(previous)
    end
end

"""
    with_task_blas_single(f)

Run `f()` with BLAS single-threaded on the OS thread the current task runs on. Call it
INSIDE the body of a threaded loop (each task, each element), inside an enclosing
[`with_blas_threads`](@ref)`(1)`. It matters for Apple Accelerate only, whose threading
switch is per OS thread (this file's header); under OpenBLAS (one process-wide thread count,
already set by `with_blas_threads`) it is just `f()`.
"""
with_task_blas_single(f) = _with_accel_threads(f, 1)

# -----------------------------------------------------------------------------------------
# OLD OPENBLAS ALLOCATOR LOCK -- warned about once at load.
# OpenBLAS_jll 0.3.30+0 (bundled with Julia <= 1.13.3) takes one process-wide lock in its
# memory allocator on every call, so Julia THREADS stop scaling at ~8 (worker processes are
# not affected). 0.3.30+1 (Julia 1.13.4, OpenBLAS PR #6105) fixes it. Measured: a
# 44-core Xeon ritzSens at 44 threads 365 -> 1498 dir/s, inversion
# 0.30 -> 1.06 items/s; M4 Pro at 12 threads 756 -> 1867 dir/s. The check reads the jll's own
# version, not `VERSION`, since a patched jll can come with any Julia. Apple Accelerate and
# MKL/AOCL (whatever libblastrampoline forwards to other than OpenBLAS) are not affected.
# MKL that GuliwerrJ loads itself (Intel, MKL.jl installed) is forwarded before this check, so
# such a session never warns. Limitation: MKL.jl loaded by the user AFTER GuliwerrJ comes too
# late -- the warning was already shown (only Julia <= 1.13.3, and only where GuliwerrJ does
# not load MKL itself: AMD, or the opt-out).
# -----------------------------------------------------------------------------------------

"First OpenBLAS_jll build without the process-wide allocator lock (Julia 1.13.4)."
const _OPENBLAS_LOCK_FIXED = v"0.3.30+1"
const _OPENBLAS_JLL_PKGID =
    Base.PkgId(Base.UUID("4536629a-c528-5b80-bd46-f80d51c5b363"), "OpenBLAS_jll")

"Version of the loaded OpenBLAS_jll (a transitive stdlib, not a dependency), `nothing` if unknown."
function _openblas_jll_version()
    try
        m = get(Base.loaded_modules, _OPENBLAS_JLL_PKGID, nothing)
        if m !== nothing
            v = pkgversion(m)
            v === nothing || return v
        end
        txt = read(joinpath(Sys.STDLIB, "OpenBLAS_jll", "Project.toml"), String)
        r = match(r"(?m)^version\s*=\s*\"([^\"]+)\"", txt)
        return r === nothing ? nothing : VersionNumber(r.captures[1])
    catch
        return nothing
    end
end

"OpenBLAS is what libblastrampoline actually forwards to (not Accelerate, MKL or AOCL)."
function _openblas_active()
    blasBackend() === :openblas || return false
    libs = BLAS.get_config().loaded_libs
    return !isempty(libs) && all(l -> occursin("openblas", lowercase(l.libname)), libs)
end

"""
    _openblas_lock_affected(active::Bool, ver) -> Bool

Pure decision: the active BLAS is OpenBLAS (`active`) and its jll version `ver` predates
the allocator-lock fix. An unknown version (`nothing`) never warns.
"""
_openblas_lock_affected(active::Bool, ver) =
    active && ver isa VersionNumber && ver < _OPENBLAS_LOCK_FIXED

"Called from `CoreTypes.__init__` after `_init_blas_backend!`: one warning per process."
function _warn_openblas_lock()
    ver = _openblas_jll_version()
    _openblas_lock_affected(_openblas_active(), ver) || return false
    @warn "GuliwerrJ: OpenBLAS_jll $ver has a process-wide allocator lock, so Julia threads " *
          "scale poorly beyond ~8. Use Julia >= 1.13.4 (`juliaup add 1.13.4`), or worker " *
          "processes instead of threads (largeCalculationsJ.md; pitfallsJ.md jNUM7)."
    return true
end

export blasBackend, with_task_blas_single, BLAS_ENV_VAR
