# =========================================================================================
# TaskScratch.jl -- work arrays owned by the running task (Julia only)
#
# Why: Julia's garbage collector stops every thread of a process while it frees discarded
# temporaries ("stop the world"), so a threaded sweep whose per-angle temporaries come to
# ~10 MB per direction spends 20 % of its wall time in GC on 12 threads (B2CEN census), while
# separate processes do not share that cost. Reusing work arrays removes the garbage.
#
# task_scratch(slot, T, dims...) returns an Array{T} of size `dims` whose memory belongs to
# the CURRENT TASK and is handed out again on that task's next call with the same `slot` and
# `T` ("similar once per task"). The memory lives in the task's task_local_storage, so:
#   - two tasks never share a buffer (no global or module-level buffer; tasks that migrate
#     between OS threads keep their own storage -- never indexed by threadid());
#   - a threaded loop (Threads.@threads :dynamic) runs each chunk of elements in one task,
#     so a buffer is allocated once per chunk, not once per element;
#   - the buffer is freed with the task (for the main task: kept for the session).
#
# RULES for callers (each one is what makes the reuse safe):
#   1. Contents are undefined on return (like `Array{T}(undef, ...)`): fill before reading.
#   2. A scratch array must not outlive the call that asked for it -- never returned to a
#      caller who keeps it, never stored in a result. A function that returns one says so
#      in its docstring, and its caller is bound by the same rule.
#   3. One slot per use site: two arrays alive at the same time need two slot names
#      (`:calcDisplacement_Er` and `:calcDisplacement_Ei`, not one name twice). Slot names
#      are prefixed by the owning function so that nested calls cannot collide.
#
# The array is a plain dense column-major Array (Base.wrap over a Memory block), so BLAS and
# LAPACK see exactly the layout of a fresh array of that size: results are bit-identical.
# A block only grows (to 1.25x the request when it must grow), so slowly varying sizes (the
# number of kept modes changes from angle to angle) do not re-allocate every call.
# =========================================================================================

const _TASK_SCRATCH_KEY = :GuliwerrJ_task_scratch

function _task_scratch_dict()
    tls = task_local_storage()
    d = get(tls, _TASK_SCRATCH_KEY, nothing)
    if d === nothing
        d = Dict{Tuple{Symbol,DataType},Any}()
        tls[_TASK_SCRATCH_KEY] = d
    end
    return d::Dict{Tuple{Symbol,DataType},Any}
end

"""
    task_scratch(slot::Symbol, ::Type{T}, dims::Int...) -> Array{T,N}

A work array of size `dims` owned by the current task, reused by that task's next call with
the same `slot` and `T`. Contents undefined. Must not outlive the calling function (see the
rules in `core/TaskScratch.jl`).
"""
function task_scratch(slot::Symbol, ::Type{T}, dims::Vararg{Int,N}) where {T,N}
    len = prod(dims; init = 1)
    d = _task_scratch_dict()
    key = (slot, T)
    mem = get(d, key, nothing)
    if mem === nothing || length(mem::Memory{T}) < len
        mem = Memory{T}(undef, max(len, mem === nothing ? 0 : ceil(Int, 1.25 * len)))
        d[key] = mem
    end
    return Base.wrap(Array, mem::Memory{T}, dims)::Array{T,N}
end

"""
    task_scratch_bytes() -> Int

Bytes held by the current task's scratch blocks (diagnostics and tests).
"""
function task_scratch_bytes()
    d = get(task_local_storage(), _TASK_SCRATCH_KEY, nothing)
    d === nothing && return 0
    return sum(m -> sizeof(m), values(d); init = 0)
end
