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
export quiet_off_main

"Initialize MPI if it is not yet (MPI.jl's `MPI.Init`)."
init_mpi() = (MPI.Initialized() || MPI.Init(); nothing)

"The number of MPI processes, hence of parts."
num_ranks() = (init_mpi(); MPI.Comm_size(MPI.COMM_WORLD))

"""
    i_am_main_rank() -> Bool

Whether this process is MAIN, rank 0 of `MPI.COMM_WORLD`. File writes, Gmsh and logs happen there only.
Initializes MPI if it is not yet: before, a process cannot know its rank (until 2026-12-19 every process
answered true then, and the first logs of a run on several processes were printed by every rank).
"""
i_am_main_rank() = (init_mpi(); MPI.Comm_rank(MPI.COMM_WORLD) == 0)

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

`@info` and `@warn`, printed by MAIN only (rank 0). Every rank evaluates the message and the
values, as it runs every other line, so a message may contain a collective call (`on_main`,
`global_sum`, `sum` of a distributed integral, `norm` of a distributed vector). Every value in
it must therefore exist on every rank: the result of [`on_main_only`](@ref), for instance, is
`nothing` off MAIN.

Until 2026-12-19 the other ranks skipped the message: a collective call in it ran on MAIN
alone, and MAIN's next collective paired with another call on the other ranks (seen in phase
5: an `on_main` in a message made the next `PetscInitialize` fail on the other ranks, MPI error
"Invalid buffer pointer").
"""
macro info_main(args...)
    return log_on_main(Symbol("@info"), __source__, args)
end

macro warn_main(args...)
    return log_on_main(Symbol("@warn"), __source__, args)
end

# Evaluate the message and the values on every rank, in a scope of their own, then log on MAIN.
# The keys of the log record are those the plain macro would give: `key = value` keeps its key,
# a bare variable `x` is logged as `x = value`.
function log_on_main(logmacro::Symbol, source::LineNumberNode, args::Tuple)
    main = GlobalRef(@__MODULE__, :i_am_main_rank)
    evaluated, logged = Expr[], Any[]
    for (k, a) in enumerate(args)
        if a isa Expr && a.head === :(=) && a.args[1] isa Symbol
            v = gensym(a.args[1])
            push!(evaluated, :($v = $(a.args[2])))
            push!(logged, Expr(:(=), a.args[1], v))
        elseif k > 1 && a isa Symbol
            v = gensym(a)
            push!(evaluated, :($v = $a))
            push!(logged, Expr(:(=), a, v))
        elseif k == 1
            v = gensym(:msg)
            push!(evaluated, :($v = $a))
            push!(logged, v)
        else
            throw(ArgumentError("@info_main/@warn_main take a message, then `key = value` or bare variables; got $a"))
        end
    end
    logcall = Expr(:macrocall, logmacro, source, logged...)
    return esc(Expr(:let, Expr(:block), Expr(:block, evaluated..., Expr(:&&, Expr(:call, main), logcall), nothing)))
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

"""
    quiet_off_main(f) -> f()

Run `f()` with the logging (`@info`, `@warn`) and the standard output of every rank but MAIN discarded, and
return its result. For code of another package that prints on every rank, as SegregatedVMSSolver's `solve_case`
does: its own `solve` silences the other ranks, but VA calls `setup_case` and `solve_case` directly. Errors are
exceptions, not prints: they still propagate. Not collective.
"""
function quiet_off_main(f)
    i_am_main_rank() && return f()
    return Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
        redirect_stdout(f, devnull)
    end
end

end
