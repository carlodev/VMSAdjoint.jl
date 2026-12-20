#############################################################################
# PETSc field split of the coupled velocity–pressure system
#############################################################################
#
# PETSc's block preconditioners (PCFIELDSPLIT: Schur complement factorizations,
# block Gauss–Seidel and Jacobi) need to know which rows of the matrix are
# velocity and which are pressure. The matrix is the one VA's PETSc solver
# already assembles (Gridap's consecutive multi-field style); the rows of each
# field come from the free DOFs of the velocity–pressure space
# (`field_split_rows`) and go to PETSc as index sets (`PCFieldSplitSetIS`), named
# `u` and `p`: their options are `-adj_fieldsplit_u_...` and `-adj_fieldsplit_p_...`.
# So the PETSc options alone choose between the monolithic solver and the block
# preconditioners.
#
# GridapPETSc wraps no `PCFieldSplitSetIS` (0.5.3 and 0.5.9), and 0.5.3 no index
# set function, so the few PETSc functions needed are called here, from the
# PETSc library GridapPETSc loaded.
#############################################################################

"""
    FieldSplitRows(velocity, pressure)

The rows of the coupled velocity–pressure matrix that this rank owns, per field, as
PETSc numbers them: 0-based global indices (GridapPETSc gives a row the global DOF id
minus one).
"""
struct FieldSplitRows
    velocity::Vector{PetscInt}
    pressure::Vector{PetscInt}
end

"""
    field_split_rows(Y, D) -> FieldSplitRows

Collective. The velocity and pressure rows this rank owns in the matrices assembled on
the velocity–pressure space `Y` (consecutive multi-field style, one part per rank, as
`va_parts()` makes): the free DOFs of a velocity marked 1 in each of its `D`
components and a pressure marked 2, from their global ids. Any dimension.
"""
function field_split_rows(Y, D::Integer)
    marks = get_free_dof_values(interpolate([VectorValue(ntuple(_ -> 1.0, D)), 2.0], Y))
    rows = map(partition(marks), partition(axes(marks, 1))) do values, ids
        own = view(values, own_to_local(ids))
        gids = own_to_global(ids)
        all(v -> v == 1.0 || v == 2.0, own) || error("field_split_rows: a free DOF of the velocity–pressure space " *
                                                    "is neither velocity nor pressure")
        FieldSplitRows(PetscInt.(gids[own.==1.0] .- 1), PetscInt.(gids[own.==2.0] .- 1))
    end
    return getany(rows)
end

"The C function `name` of the PETSc library that GridapPETSc loaded (`nothing` if it has none, with `throw_error = false`)."
petsc_function(name::Symbol; throw_error::Bool=true) =
    Base.Libc.Libdl.dlsym(GridapPETSc.libpetsc_handle[], name; throw_error)

"""
    register_schur_complement() -> Bool

Register PETSc's Schur complement matrix type (`MATSCHURCOMPLEMENT`, which a Schur
field split creates) for the PETSc session just started; `false` if the library has no
`MatCreate_SchurComplement` to register. Call it after each `PetscInitialize`.

PETSc 3.15.2 (PETSc_jll, the local pin) registers the type only in the first session of
a process: from the second on, a Schur field split stops with "Unknown Mat type given:
schurcomplement" (error 86), and VA opens one session per design (2026-12-20). Registering
it again is harmless when it is registered.
"""
function register_schur_complement()
    create = petsc_function(:MatCreate_SchurComplement; throw_error=false)
    isnothing(create) && return false
    @check_error_code ccall(petsc_function(:MatRegister), Cint, (Cstring, Ptr{Cvoid}), "schurcomplement", create)
    return true
end

const PETSC_COPY_VALUES = Cint(0)   # PetscCopyMode

"The preconditioner of the PETSc solver `ksp` (a `Ref{KSP}`, as GridapPETSc's setup functions get it)."
function petsc_pc(ksp)
    pc = Ref{PC}()
    @check_error_code GridapPETSc.PETSC.KSPGetPC(ksp[], pc)
    return pc[]
end

"The type of the PETSc preconditioner `pc` (`\"asm\"`, `\"fieldsplit\"`, ...); `\"\"` before it has one."
function pc_type(pc::PC)
    t = Ref{Ptr{UInt8}}(C_NULL)
    @check_error_code ccall(petsc_function(:PCGetType), Cint, (Ptr{Cvoid}, Ptr{Ptr{UInt8}}), pc.ptr, t)
    return t[] == C_NULL ? "" : unsafe_string(t[])
end

"""
    set_field_split!(ksp, rows::Union{Nothing,FieldSplitRows}) -> Bool

Collective. When the options gave the PETSc solver `ksp` the preconditioner
`fieldsplit`, give it the splits `u` (the velocity rows of `rows`) and `p` (the
pressure rows), and return `true`; with another preconditioner do nothing and
return `false`. Call it after `KSPSetFromOptions` and before the solver's setup.
"""
function set_field_split!(ksp, rows::Union{Nothing,FieldSplitRows})
    pc = petsc_pc(ksp)
    pc_type(pc) == "fieldsplit" || return false
    isnothing(rows) && throw(ArgumentError(
        "the PETSc options ask for the preconditioner fieldsplit, but this solve has no velocity and pressure rows " *
        "(a CoupledPETScSolver without `field_split`: build it with coupled_solver(Y, D))"))
    comm = Ref{MPI.MPI_Comm}()
    @check_error_code ccall(petsc_function(:PetscObjectGetComm), Cint, (Ptr{Cvoid}, Ptr{MPI.MPI_Comm}), pc.ptr, comm)
    for (name, idx) in (("u", rows.velocity), ("p", rows.pressure))
        is = Ref{Ptr{Cvoid}}(C_NULL)
        @check_error_code ccall(petsc_function(:ISCreateGeneral), Cint,
            (MPI.MPI_Comm, PetscInt, Ptr{PetscInt}, Cint, Ptr{Ptr{Cvoid}}),
            comm[], length(idx), idx, PETSC_COPY_VALUES, is)
        # the preconditioner keeps its own reference to the index set
        @check_error_code ccall(petsc_function(:PCFieldSplitSetIS), Cint, (Ptr{Cvoid}, Cstring, Ptr{Cvoid}),
            pc.ptr, name, is[])
        @check_error_code ccall(petsc_function(:ISDestroy), Cint, (Ptr{Ptr{Cvoid}},), is)
    end
    return true
end

"""
    petsc_ksp_setup(prefix, rows) -> Function

The setup function of a PETSc solver (GridapPETSc's `PETScLinearSolver(setup)`) whose
options start with `-<prefix>`: its options, then, when they choose the
preconditioner `fieldsplit`, the velocity and pressure rows `rows` as its splits `u`
and `p` ([`set_field_split!`](@ref)).
"""
function petsc_ksp_setup(prefix::AbstractString, rows::Union{Nothing,FieldSplitRows})
    return function (ksp)
        @check_error_code GridapPETSc.PETSC.KSPSetOptionsPrefix(ksp[], prefix)
        @check_error_code GridapPETSc.PETSC.KSPSetFromOptions(ksp[])
        set_field_split!(ksp, rows)
        return nothing
    end
end
