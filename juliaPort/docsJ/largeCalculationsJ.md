# GuliwerrJ — large calculations

How to use every core of a machine when a calculation runs for minutes to days: many
orientations, materials or parameter points, each one an ordinary GuliwerrJ sweep. For a
single sweep nothing here is needed — `-t auto` (`quickStartJ.md`) already spreads its angles
over the threads, as long as nothing else is running on the machine (section 7).

## 1. Choose the kind of parallelism

| Workload | Use | Why |
|---|---|---|
| One sweep (tens to hundreds of angles) | `julia -t auto`, the sweep's own threads (`useParallel = :auto`) | No set-up cost; all angles share one copy of the structure and the Ritz precompute |
| Many independent sweeps, a few minutes in total | Threads over the sweeps, each sweep `useParallel = :never` (section 5) | Starting worker processes would cost more than it saves |
| Many independent sweeps, longer than ~1 minute | **Worker processes** (`Distributed`, section 3), one thread each | Scale much better than threads (section 2) |
| Several separate runs at once (scripts, fits, parameter scans started independently) | One process per run, `-t` = free cores ÷ runs (section 7) | The runs do not know about each other; their threads add up |

"Independent" means a job needs nothing from another job: one crystal orientation, one
material, one point of a parameter grid.

## 2. Why processes beat threads for batches

All threads of one Julia process share one memory heap. Every garbage collection — Julia's
automatic freeing of memory that is no longer used — stops all threads together, and GuliwerrJ's
solvers allocate a lot of short-lived memory. On macOS, Apple's Accelerate library (which
GuliwerrJ uses for its linear algebra, `matlabVsJuliaJ.md` §3.4) also slows down when several threads
of one process make many small LAPACK calls. Separate processes have separate heaps and do not
share these costs.

Measured on an Apple M4 Pro (8 performance + 4 efficiency cores, Julia 1.13.4, Accelerate,
GuliwerrJ 6.0.1-dev): the same total work run as P processes of T threads each,
rate as a fraction of the best layout of each workload:

| Processes × threads | Fit of a four-layer stack to ~1300 measured Green-function peak positions (threads over the peaks of one evaluation) | Ni half-space `angSweepHS` `calcMode = :full`, 90 directions (the sweep's own threading) |
|---|---|---|
| 1 × 8, 1 × 12 | 0.32, 0.33 | 0.65, 0.73 |
| 2 × 6 | 0.58 | 0.90 |
| 4 × 3 | 0.83 | 0.95 |
| 6 × 2 | 0.90 | 1.00 |
| 11 × 1 | 1.00 | 0.96 |

The fit allocates about 10 GB/s of short-lived memory; in one process its garbage collections
took 26–34 % of the time against 12 % in single-thread processes. Fine-grained threading of
such work inside one run is the weakest layout; one run on 12 threads was no faster than on 8.
Memory bandwidth was not the limit, and no start-up option changed the thread result by more
than ~5 % (garbage-collector threads, concurrent sweeping, heap-size hint, OpenBLAS instead of
Accelerate, Accelerate forced single-threaded; measured on an earlier version).

On many-core x86 machines (Intel, AMD; Linux, Windows) the gap is wider. Every garbage collection
stops all threads, so the more threads, the more of them stand idle; on a two-socket machine the
threads of one process also share one heap across both processors. Threads stop gaining after
roughly 16–22 threads, while processes keep scaling (20–25× on 44 cores). Measured on a 44-core,
two-socket Intel Xeon E5-2699A v4 (Linux, Julia 1.13.4, GuliwerrJ 6.0.1-dev),
GuliweRR's cross-platform benchmark workloads, rate as a fraction of 44 single-thread processes:

| Workload | 44 threads, one item per task | 44 threads, the sweep's own threading (`useParallel = :always`) |
|---|---|---|
| `ritzSensitivities!`, 160 directions per item | 0.70–0.74 | 0.27–0.28 |
| Green half-space sweep (`angSweepHS`, Green only) | 0.40–0.44 | 0.24–0.25 |
| Ritz half-space sweep (`angSweepHS`, Ritz only) | 0.44–0.51 | 0.22 |
| Layered sweep | 0.41–0.46 | 0.21–0.22 |
| One elasticity inversion per item | 0.49–0.50 | 0.18–0.19 |
| Full Green orientation database (5005 orientations × 180 directions) | 0.50 (66 s against 33 s; ~98 s against ~83 s with start-up) | — |

(Ranges: OpenBLAS and MKL.) The sweep's own threading is the weakest option for a batch on many
cores: it starts fresh tasks for every sweep, and one sweep of ~100 directions gives each of 44
threads only a few. Use it for one sweep at a time; put batches on worker processes (section 3)
or, for short batches, threads over the sweeps (section 5).

The operating system matters as much as the core count. On a 16-core AMD Ryzen 9950X3D (Julia
1.13.4, OpenBLAS), 16 threads over items reach 0.78–0.86 of 16 processes on the Ritz, Green and
layered sweeps and on the inversion under Linux (WSL2), but only 0.64 on the sweeps and 0.47 on
the inversion under Windows on the same machine. Processes run equally fast on both. On Windows,
both the garbage collections and the work between them take ~1.9× longer for the same amount of
allocated memory. **On Windows, put batches on processes, or run threaded work in WSL2.** On the
12-core Apple M4 Pro, with fewer threads per collection, threads over whole items (one
sweep or one inversion per task) reach 0.81–1.00 of processes.

On OpenBLAS (Linux, Windows) use Julia 1.13.4 or newer: the OpenBLAS of 1.13.0–1.13.3 caps
threads at ~8 (44 threads on a 44-core machine ran 4× slower than with 1.13.4), while processes
are not affected (`pitfallsJ.md` jNUM7). On Intel machines with MKL.jl installed, GuliwerrJ runs on
MKL (`quickStartJ.md`); it pins MKL to one thread in every worker process (unless you start the workers with
`enable_threaded_blas = true`) and inside its threaded
sweeps by itself. Other libraries you load yourself (AOCL, BLIS) still need `OMP_NUM_THREADS=1`
and `BLIS_NUM_THREADS=1` for the workers, e.g.
`addprocs(n; env = ["OMP_NUM_THREADS" => "1", "BLIS_NUM_THREADS" => "1"])` (`pitfallsJ.md` jNUM6).

The price of processes:

- **RAM.** Each worker is a complete Julia process with GuliwerrJ loaded: 0.8–1.8 GB each in
  the cases above (the orientation database ~0.9 GB, the benchmark workloads ~1.7 GB per worker;
  44 workers 35–80 GB, against ~1.5 GB for 44 threads).
- **Start-up.** Starting the workers and compiling the code on each takes ~10 s, once per run.
- **Results are copied** back to the main process. Return what you need (velocities, scores,
  a few numbers) — never whole sweep objects, which can be hundreds of MB each.

## 3. Recipe: a batch on worker processes

Save as e.g. `myBatch.jl` and run with `julia --project=juliaPort/guliwerrJ myBatch.jl outDir`
(no `-t` needed: each worker is started with one thread).

```julia
using Distributed, Serialization
addprocs(8; exeflags = ["--project=$(Base.active_project())", "-t 1"])   # number of workers: section 4

@everywhere begin                        # defined on the main process and on every worker
    using GuliwerrJ, Serialization
    function runJob(job)                 # ONE independent calculation
        P, q = job
        mat = Material(elConsts = ElastConsts([247.0, 153.0, 122.0], 2), rho = 8.912,
                       dirMat = Euler2DirMat(0.0, P, q))
        str = Structure(materIn = mat, calcParamsIn = CalcParams(relDepth = 20, legOrder = 50),
                        name = "Ni", nMaxModes = 500)
        sweep = calc(angSweepHS(structure = str, angles = collect(0.0:1.0:179.0), calcMode = :full,
                                retentionLevel = :none, useParallel = :never))
        return sweep.sawVelMap           # small result: SAW velocities per angle
    end
end

outDir = ARGS[1]; mkpath(outDir)
jobs = [(P, q) for P in 0.0:5.0:50.0 for q in 0.0:5.0:90.0]
results = pmap(eachindex(jobs)) do i
    file = joinpath(outDir, "job_$i.jls")
    isfile(file) && return deserialize(file)         # done in an earlier, interrupted run
    r = with_blas_threads(1) do
        with_task_blas_single(() -> runJob(jobs[i]))
    end
    serialize(file, r)                               # each result saved as soon as it exists
    return r
end
rmprocs(workers())
serialize(joinpath(outDir, "results.jls"), (jobs = jobs, results = results))
```

What each part does:

- `addprocs` starts the worker processes with the same environment (`--project`) as the main
  one. `@everywhere` runs the block on all of them, so each knows `runJob`.
- `pmap` hands the jobs out one at a time to whichever worker is free, so fast and slow jobs
  balance themselves.
- `with_blas_threads(1)` and `with_task_blas_single` keep the linear algebra on one thread per
  job (`pitfallsJ.md` jNUM1); several BLAS threads per worker would only compete with the other
  workers.
- `useParallel = :never` inside the job: the worker has one thread anyway; it states the intent.
- The per-job files make the batch **restartable**: run the same command again after an
  interruption and the finished jobs are read back instead of recomputed. Delete `outDir` to
  start afresh. Serialised files are for the same Julia version only; store final results in
  your own format if you need them long term.

A job that throws an error stops `pmap`. For long unattended runs, catch errors inside the
`pmap` body (`try ... catch e; return sprint(showerror, e); end`) and check the results
afterwards.

## 4. How many workers

- **Start from the number of physical cores.** Logical "threads" from SMT (simultaneous
  multithreading, "hyperthreading", two logical CPUs per core on most x86 processors) add little
  and not reliably: on the 44-core Xeon above, 88 instead of 44 workers or threads gave −14 % (Ritz
  sweeps) to +24 % (Green sweeps), the inversion level. On the 16-core Ryzen 9950X3D, 32 instead of
  16 processes gave −17 % to +1 % on the sweeps (and needed 52 GB of RAM instead of 28 GB), 32
  threads +5 % to +20 % on the sweeps and −33 % on the inversion. The exception there was the Green
  orientation database (a 200-point velocity grid per direction): 1.5× faster on 32 threads and
  1.7× on 32 processes. So measure your own workload before using every logical CPU. `-t auto`
  takes every logical CPU (88 and 32 in the examples), so on an SMT machine give `-t` the number of
  physical cores unless you have measured otherwise. Apple Silicon has no SMT.
- **Windows: one logical CPU per core.** The Windows scheduler sometimes places two busy workers
  on the two logical CPUs of one core while other cores idle: on the Ryzen above, two processes ran
  1.44–1.64× faster than one instead of 1.92–1.97× when pinned to two separate cores (WSL2
  1.71–1.80× without pinning). Start Julia with an affinity mask that takes one logical CPU of each
  core; the workers inherit it. Where logical CPUs 2k and 2k+1 share a core (check the numbering,
  e.g. with Sysinternals Coreinfo), from `cmd`: `start "" /affinity 55555555 julia ...` for 16
  cores (even logical CPUs 0–30). Linux and macOS spread workers over cores by themselves.
- **Cores of unequal speed.** On processors with slower efficiency cores, a worker on an
  efficiency core finishes its job later; with many jobs `pmap` balances this and every core
  still adds throughput. On the M4 Pro above, its 4 efficiency cores together added ~10 % (about
  one performance core). With only a few long jobs, the slow workers become the tail: use only
  the fast cores.
- **RAM.** Workers × (1–2 GB) plus the main process must fit comfortably in memory; check with
  the first few jobs (`Sys.maxrss()` on a worker, or Activity Monitor / `top`).
- Leave a core free if you want to keep using the machine.

## 5. Threads over several sweeps (short batches)

For a batch of a few minutes, use threads over the sweeps instead (`julia -t auto`):

```julia
results = Vector{Any}(undef, length(jobs))
with_blas_threads(1) do
    Threads.@threads :dynamic for i in eachindex(jobs)
        results[i] = with_task_blas_single(() -> runJob(jobs[i]))   # runJob as above
    end
end
```

Each task writes only its own slot of `results`; never accumulate into a shared variable from
inside the loop (`pitfallsJ.md` jNUM1).

## 6. Long runs

- Test the job on two or three points first and time it; multiply up before starting the
  full batch.
- Keep the machine awake: on macOS start the run under `caffeinate -i julia ...`; on Linux run it
  inside `tmux` or with `nohup` so closing the terminal does not stop it.
- On a laptop, run on mains power: power-saving settings on battery can slow the processor down.
- Other heavy programs running at the same time slow every worker; for timings, check the
  machine is otherwise idle.

## 7. Several runs at once on one machine

Every Julia process started with `-t N` runs N threads, and separate runs know nothing about
each other: four scripts at `-t 3` and one at `-t 6` put 18 threads on a 12-core machine.

- **Check what is already running** (Activity Monitor, `top`, or
  `ps -Ao pid,pcpu,rss,etime,comm -r | head -15`) before choosing `-t`.
- **Keep the sum of `-t` over all runs within the physical cores** (on SMT machines not the
  logical CPUs, section 4). Several independent runs: give each `-t` = free cores ÷ runs. One
  run alone on the M4 Pro: `-t 8` was as fast as `-t 12` for allocation-heavy work and within
  10 % for sweeps.
- **Prefer more runs with fewer threads** when the work splits into independent runs: in the
  table of section 2, eleven single-thread runs did 3× the work of one 12-thread run for the fit,
  and 1.3× for the sweeps.
- **Which kind of work gains most from splitting:** time one step of a run at `-t 8` with
  `@timed`. If garbage collection (`gctime / time`) takes more than about 20 %, or `-t 12` is no
  faster than `-t 8`, the run's threads mostly wait for each other's memory clean-ups — split
  the work into more processes with fewer threads (the fit above). Threads over whole items (one
  sweep or one inversion per task) gain little from splitting on the M4 Pro (section 2).
- **RAM:** each run is a full Julia process, 0.8–1.9 GB in the cases above.

Oversubscription — more threads than cores — costs less than one might fear, measured on the
M4 Pro with the two workloads of section 2:

| Layout on 12 cores | Total throughput | Each run |
|---|---|---|
| 4 × 3 + 1 × 6 (18 threads) | unchanged (within 5 % of 4 × 3) | 20–31 % slower than alone in 4 × 3 |
| 2 × 12 (24 threads) | −4 % (fit) to −21 % (sweeps) against the best layout | — |

So up to about 1.5× the cores is acceptable when the total matters and no single run's finish
time does (several overnight runs, a short run started next to long ones). Avoid it when one run
gates the next step, and avoid twice the cores or more.
