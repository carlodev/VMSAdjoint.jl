"""
    Parallel

How VMSAdjoint runs on several MPI processes (phase 5). VA is distributed-only: every model is a
GridapDistributed model with one part per MPI process of `MPI.COMM_WORLD`, and a serial run is one process,
one part. Run a script on N processes with `mpiexec -n N julia --project=. script.jl` (MPI.jl's `mpiexec`).

- [`va_parts`](@ref): the parts, one per process, created once.
- File I/O, Gmsh and logging happen on MAIN (rank 0) only: [`i_am_main_rank`](@ref), [`@info_main`](@ref),
  [`@warn_main`](@ref), [`on_main`](@ref) (run on MAIN, give its result to every rank).
- Reductions are global ([`global_sum`](@ref), [`global_max`](@ref), [`global_min`](@ref)), and errors are raised
  collectively: every rank reduces the same flag or values first, then all throw (or [`on_main`](@ref) passes
  MAIN's error on).

PartitionedArrays' debug backend (`with_debug`, several parts in one process) is not supported: GridapPETSc needs MPI
parts, and the debug backend sleeps 0.2 s in every exchange (phase 4).
"""
module Parallel

using MPI
using PartitionedArrays: distribute_with_mpi

export va_parts
export num_ranks
export i_am_main_rank
export @info_main, @warn_main
export global_sum, global_max, global_min, global_any
export bcast_main
export on_main
export on_main_only

"Initialize MPI if it is not yet (MPI.jl's `MPI.Init`)."
init_mpi() = (MPI.Initialized() || MPI.Init(); nothing)

"The number of MPI processes, hence of parts."
num_ranks() = (init_mpi(); MPI.Comm_size(MPI.COMM_WORLD))

"""
    i_am_main_rank() -> Bool

Whether this process is MAIN, rank 0 of `MPI.COMM_WORLD` (true before MPI is initialized: then there is one
process). File writes, Gmsh and logs happen there only.
"""
i_am_main_rank() = !MPI.Initialized() || MPI.Comm_rank(MPI.COMM_WORLD) == 0

const PARTS = Ref{Any}(nothing)

"""
    va_parts() -> parts

The parts of VMSAdjoint's distributed models: one per MPI process of `MPI.COMM_WORLD`, part `p` on rank `p - 1`
(PartitionedArrays' `distribute_with_mpi`). Created on first use and shared by every model and every SVMS run of the
process, so the communicator is duplicated once.
"""
function va_parts()
    if PARTS[] === nothing
        init_mpi()
        PARTS[] = distribute_with_mpi(LinearIndices((MPI.Comm_size(MPI.COMM_WORLD),)))
    end
    return PARTS[]
end

"""
    @info_main msg [key = value ...]
    @warn_main msg [key = value ...]

`@info` and `@warn`, on MAIN only (rank 0). Every rank evaluates nothing of the message elsewhere.

So never put a collective call in the message (`on_main`, `global_sum`, `sum` of a distributed
integral, `norm` of a distributed vector): it would run on MAIN alone, and MAIN's next
collective would pair with another call on the other ranks. Compute the value first, then log
it. Seen in phase 5: an `on_main` inside the message made the next `PetscInitialize` fail on
the other ranks (MPI error "Invalid buffer pointer").
"""
macro info_main(args...)
    f = GlobalRef(@__MODULE__, :i_am_main_rank)
    return esc(Expr(:&&, Expr(:call, f), Expr(:macrocall, Symbol("@info"), __source__, args...)))
end

macro warn_main(args...)
    f = GlobalRef(@__MODULE__, :i_am_main_rank)
    return esc(Expr(:&&, Expr(:call, f), Expr(:macrocall, Symbol("@warn"), __source__, args...)))
end

"Collective. The sum over the ranks of `x` (a number or an array of numbers), on every rank."
global_sum(x) = (init_mpi(); MPI.Allreduce(x, +, MPI.COMM_WORLD))

"Collective. The maximum over the ranks of `x` (elementwise for an array), on every rank."
global_max(x) = (init_mpi(); MPI.Allreduce(x, max, MPI.COMM_WORLD))

"Collective. The minimum over the ranks of `x` (elementwise for an array), on every rank."
global_min(x) = (init_mpi(); MPI.Allreduce(x, min, MPI.COMM_WORLD))

"Collective. Whether `flag` is true on any rank, on every rank: the flag to reduce before raising an error collectively."
global_any(flag::Bool) = global_max(Int(flag)) == 1

"Collective. MAIN's `x`, on every rank (MPI.jl's `bcast`, which serializes any Julia value)."
bcast_main(x) = (init_mpi(); MPI.bcast(x, MPI.COMM_WORLD; root=0))

"""
    on_main_only(f) -> f() on MAIN, `nothing` elsewhere

Collective. Run `f()` on MAIN only (file I/O, Gmsh) and return its result there; the other ranks get `nothing`. If it
throws on MAIN, every rank throws: MAIN the original exception, the others an `ErrorException` with its message.
"""
function on_main_only(f)
    result, err = nothing, nothing
    if i_am_main_rank()
        try
            result = f()
        catch e
            err = e
        end
    end
    msg = bcast_main(err === nothing ? nothing : sprint(showerror, err))
    if msg !== nothing
        i_am_main_rank() && throw(err)
        error("on the main rank: $msg")
    end
    return result
end

"""
    on_main(f) -> f()

Collective. Run `f()` on MAIN only (file I/O, Gmsh) and return its result on every rank (broadcast). Errors as
[`on_main_only`](@ref).
"""
on_main(f) = bcast_main(on_main_only(f))

end
