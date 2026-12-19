# Run test/mpi/mpi_checks.jl on one process, then on --np processes (default 2), with MPI.jl's mpiexec, into the
# same folder --out (default: a new temporary folder). The second run compares itself with the first.
#
#   julia +1.12.6 --startup-file=no --project=. test/mpi/run_mpi_checks.jl [--np=2] [--out=DIR]

using MPI

cli_option(name, default) = (a = filter(startswith("--$name="), ARGS); isempty(a) ? default : split(last(a), "="; limit=2)[2])

np = parse(Int, cli_option("np", "2"))
out = abspath(cli_option("out", mktempdir(; cleanup=false)))
script = joinpath(@__DIR__, "mpi_checks.jl")
project = dirname(dirname(@__DIR__))
julia = Base.julia_cmd()
for n in (1, np)
    @info "mpi_checks.jl on $n process(es), into $out"
    run(`$(mpiexec()) -n $n $julia --startup-file=no --project=$project $script --out=$out`)
end
println("Results in $out")
