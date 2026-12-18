!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This program is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU General Public License
! *  as published by the Free Software Foundation; either version 2
! *  of the License, or (at your option) any later version.
! *
! *  This program is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! *  GNU General Public License for more details.
! *
! *  You should have received a copy of the GNU General Public License
! *  along with this program (in file fem/GPL-2); if not, write to the
! *  Free Software Foundation, Inc., 51 Franklin Street, Fifth Floor,
! *  Boston, MA 02110-1301, USA.
! *
! *****************************************************************************/
!
!/******************************************************************************
! *
! *  Authors:   Eelis Takala(Trafotek Oy) and Juha Ruokolainen(CSC)
! *  Emails:    eelis.takala@trafotek.fi and Juha.Ruokolainen@csc.fi
! *  Web:       http://www.trafotek.fi and http://www.csc.fi/elmer
! *  Addresses: Trafotek Oy
! *             Kaarinantie 700
! *             Turku
! *
! *             and
! *
! *             CSC - IT Center for Science Ltd.
! *             Keilaranta 14
! *             02101 Espoo, Finland
! *
! *  Original Date: October 2015
! *
! *****************************************************************************/

MODULE CircuitUtils

    USE DefUtils
    IMPLICIT NONE

    ! Largest number of strand pieces one element may be cut into. An element
    ! straddles as many strands as the layout is fine; FoilSheetPieces is fatal
    ! above this instead of running off the buffer.
    INTEGER, PARAMETER :: MaxFoilSheetPieces = 1024

    ! Largest relative change of the timestep that VBDF_CRS still treats as a
    ! constant step; the transient ladders follow it.
    REAL(KIND=dp), PARAMETER :: ConstantStepTolerance = 1.0e-6_dp

    ! Highest 'Homogenization Ladder Order' of a Foster reluctivity ladder. It
    ! sizes the fixed ladder arrays of the solvers and post processing.
    INTEGER, PARAMETER :: MaxHomogLadderOrder = 6

    ! Local directions of a homogenized block, in the order of RotM's columns.
    CHARACTER(LEN=5), PARAMETER :: HomogDirName(3) = ['Alpha', 'Beta ', 'Gamma']

    !> Element quadrature of the foil sheet strand integrals, shared by the
    !> harmonic and the transient kernel and by the strand checks. A linear tet
    !> keeps its pieces as barycentric centroids and volume fractions; a linear
    !> wedge (Wedge) as local coordinates (pRef), physical volumes (pAbs), the
    !> virtual tetrahedron they lie in (pSub, centroid in pBary) and its strand
    !> direction (pT), with the nodes (WTv), nodal gradients (WGrad) and signed
    !> volumes (WVol) of the three virtual tetrahedra and the global edge signs
    !> (WFlip), see FoilSheetWedgePieces. The wedge arrays are only defined for
    !> wedges.
    TYPE FoilSheetQuad_t
      LOGICAL :: Exact = .TRUE., Wedge = .FALSE.
      INTEGER :: nItem = 0
      INTEGER :: pCell(MaxFoilSheetPieces) = 0, pSeg(MaxFoilSheetPieces) = 0
      REAL(KIND=dp) :: pVol(MaxFoilSheetPieces) = 0._dp
      REAL(KIND=dp) :: pBary(4,MaxFoilSheetPieces) = 0._dp
      REAL(KIND=dp) :: pRef(3,MaxFoilSheetPieces), pAbs(MaxFoilSheetPieces), &
          pT(3,MaxFoilSheetPieces)
      INTEGER :: pSub(MaxFoilSheetPieces), WTv(4,3), WFlip(9)
      REAL(KIND=dp) :: WGrad(3,4,3), WVol(3)
      TYPE(GaussIntegrationPoints_t) :: IP
    END TYPE FoilSheetQuad_t

    ! Line integrals of the nine reference edge functions of a linear wedge
    ! (GetEdgeBasis, edge i oriented as in its edge map) along the straight
    ! reference segment from vertex a to vertex b, times two: WedgePairInt2(i,a,b).
    ! Along a wedge edge only its own function counts (+-1), along a diagonal of a
    ! quadrilateral face each edge of that face gives +-1/2. The covariant map
    ! makes them the same on every wedge (FoilSheetWedgeCoupling). A constant, so
    ! that threaded assembly needs no first-use initialisation and no lock.
    INTEGER, PARAMETER, PRIVATE :: WedgePairInt2(9,6,6) = RESHAPE([ &
         0,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 1, b = 1
        -2,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 2, b = 1
         0,  0,  2,  0,  0,  0,  0,  0,  0, &  ! a = 3, b = 1
         0,  0,  0,  0,  0,  0, -2,  0,  0, &  ! a = 4, b = 1
        -1,  0,  0, -1,  0,  0, -1, -1,  0, &  ! a = 5, b = 1
         0,  0,  1,  0,  0,  1, -1,  0, -1, &  ! a = 6, b = 1
         2,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 1, b = 2
         0,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 2, b = 2
         0, -2,  0,  0,  0,  0,  0,  0,  0, &  ! a = 3, b = 2
         1,  0,  0,  1,  0,  0, -1, -1,  0, &  ! a = 4, b = 2
         0,  0,  0,  0,  0,  0,  0, -2,  0, &  ! a = 5, b = 2
         0, -1,  0,  0, -1,  0,  0, -1, -1, &  ! a = 6, b = 2
         0,  0, -2,  0,  0,  0,  0,  0,  0, &  ! a = 1, b = 3
         0,  2,  0,  0,  0,  0,  0,  0,  0, &  ! a = 2, b = 3
         0,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 3, b = 3
         0,  0, -1,  0,  0, -1, -1,  0, -1, &  ! a = 4, b = 3
         0,  1,  0,  0,  1,  0,  0, -1, -1, &  ! a = 5, b = 3
         0,  0,  0,  0,  0,  0,  0,  0, -2, &  ! a = 6, b = 3
         0,  0,  0,  0,  0,  0,  2,  0,  0, &  ! a = 1, b = 4
        -1,  0,  0, -1,  0,  0,  1,  1,  0, &  ! a = 2, b = 4
         0,  0,  1,  0,  0,  1,  1,  0,  1, &  ! a = 3, b = 4
         0,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 4, b = 4
         0,  0,  0, -2,  0,  0,  0,  0,  0, &  ! a = 5, b = 4
         0,  0,  0,  0,  0,  2,  0,  0,  0, &  ! a = 6, b = 4
         1,  0,  0,  1,  0,  0,  1,  1,  0, &  ! a = 1, b = 5
         0,  0,  0,  0,  0,  0,  0,  2,  0, &  ! a = 2, b = 5
         0, -1,  0,  0, -1,  0,  0,  1,  1, &  ! a = 3, b = 5
         0,  0,  0,  2,  0,  0,  0,  0,  0, &  ! a = 4, b = 5
         0,  0,  0,  0,  0,  0,  0,  0,  0, &  ! a = 5, b = 5
         0,  0,  0,  0, -2,  0,  0,  0,  0, &  ! a = 6, b = 5
         0,  0, -1,  0,  0, -1,  1,  0,  1, &  ! a = 1, b = 6
         0,  1,  0,  0,  1,  0,  0,  1,  1, &  ! a = 2, b = 6
         0,  0,  0,  0,  0,  0,  0,  0,  2, &  ! a = 3, b = 6
         0,  0,  0,  0,  0, -2,  0,  0,  0, &  ! a = 4, b = 6
         0,  0,  0,  0,  2,  0,  0,  0,  0, &  ! a = 5, b = 6
         0,  0,  0,  0,  0,  0,  0,  0,  0 &  ! a = 6, b = 6
        ], [9,6,6])
    !> Ticket dispenser for circuit model generations. Never reset, so a number
    !> drawn from it identifies both an instance and one build of that instance.
    INTEGER, PRIVATE, SAVE :: CircuitsGenerationCounter = 0

CONTAINS

!------------------------------------------------------------------------------
!> Generation number of the circuit model currently being worked on.
!>
!> Every routine in the package that caches something behind a "first time
!> through" test compares its own saved copy against this instead of using a
!> logical flag, so that one number invalidates all of those caches at once
!> without anything having to enumerate them. Values cached this way include
!> dim, CSymmetry, the W potential variable and the element variable handles -
!> all of which point at, or are derived from, structures that a rebuild
!> replaces.
!>
!> Because the numbers are drawn from a single counter over all instances, the
!> same test also catches a switch to a different circuit solver: its container
!> carries a different generation, so the caches re-derive rather than serve the
!> other instance's values.
!------------------------------------------------------------------------------
  FUNCTION CircuitsGeneration() RESULT (Gen)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Gen

    Gen = 0
    IF( ASSOCIATED(CurrentModel % CircuitModel) ) THEN
      Gen = CurrentModel % CircuitModel % Generation
    END IF
!------------------------------------------------------------------------------
  END FUNCTION CircuitsGeneration
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Draw the next generation number. Used when a container is claimed and again
!> whenever its contents are torn down, so that no cache can survive either.
!------------------------------------------------------------------------------
  FUNCTION NewCircuitsGeneration() RESULT (Gen)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Gen

    CircuitsGenerationCounter = CircuitsGenerationCounter + 1
    Gen = CircuitsGenerationCounter
!------------------------------------------------------------------------------
  END FUNCTION NewCircuitsGeneration
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The circuit model owned by the given circuit solver, claimed on first use.
!>
!> The containers are held in one array indexed by solver id rather than in a
!> list that grows: the entries must not move, since Model % CircuitModel points
!> into them. An unclaimed entry is inert, and costs a few tens of bytes.
!------------------------------------------------------------------------------
  FUNCTION GetCircuitModel(Solver) RESULT (Ckt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t), TARGET :: Solver
    TYPE(CircuitModel_t), POINTER :: Ckt
    INTEGER :: i

    i = Solver % SolverId
    IF( i < 1 .OR. i > CurrentModel % NumberOfSolvers ) THEN
      CALL Fatal('GetCircuitModel','Solver has no usable solver id: '//I2S(i))
    END IF

    IF(.NOT. ASSOCIATED(CurrentModel % CircuitModels) ) THEN
      ALLOCATE( CurrentModel % CircuitModels(CurrentModel % NumberOfSolvers) )
    END IF

    Ckt => CurrentModel % CircuitModels(i)

    IF( Ckt % SolverId == 0 ) THEN
      Ckt % SolverId = i
      ! Model % Solvers(i) rather than the dummy: the dummy has TARGET so that
      ! this is legal to write, but the association would go undefined on return.
      Ckt % Solver => CurrentModel % Solvers(i)
      Ckt % Generation = NewCircuitsGeneration()
      CALL Info('GetCircuitModel','Created circuit model for solver: '//I2S(i),Level=8)
    END IF
!------------------------------------------------------------------------------
  END FUNCTION GetCircuitModel
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> How many circuit solvers this run has.
!>
!> Every circuit solver claims its container in its _init routine, so this is
!> the real count from the start of the simulation, not a count of the ones that
!> happen to have been built so far.
!------------------------------------------------------------------------------
  FUNCTION CircuitModelCount() RESULT (Cnt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Cnt
    INTEGER :: i

    Cnt = 0
    IF(.NOT. ASSOCIATED(CurrentModel % CircuitModels) ) RETURN
    DO i=1,SIZE(CurrentModel % CircuitModels)
      IF( CurrentModel % CircuitModels(i) % SolverId /= 0 ) Cnt = Cnt + 1
    END DO
!------------------------------------------------------------------------------
  END FUNCTION CircuitModelCount
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Make the given circuit model the one the package reads its state from.
!------------------------------------------------------------------------------
  SUBROUTINE SetCircuitModel(Ckt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(CircuitModel_t), POINTER :: Ckt

    CurrentModel % CircuitModel => Ckt
!------------------------------------------------------------------------------
  END SUBROUTINE SetCircuitModel
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The circuit model built on the given FEM solver.
!------------------------------------------------------------------------------
  FUNCTION GetCircuitModelOfASolver(ASolver) RESULT (Ckt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t), POINTER :: ASolver
    TYPE(CircuitModel_t), POINTER :: Ckt
    INTEGER :: i

    Ckt => NULL()
    IF(.NOT. ASSOCIATED(ASolver) ) RETURN
    IF(.NOT. ASSOCIATED(CurrentModel % CircuitModels) ) RETURN

    DO i=1,SIZE(CurrentModel % CircuitModels)
      IF( CurrentModel % CircuitModels(i) % SolverId == 0 ) CYCLE
      IF( ASSOCIATED(CurrentModel % CircuitModels(i) % ASolver, ASolver) ) THEN
        Ckt => CurrentModel % CircuitModels(i)
        RETURN
      END IF
    END DO
!------------------------------------------------------------------------------
  END FUNCTION GetCircuitModelOfASolver
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The circuit model a consumer solver works on, without claiming one of its own.
!>
!> Used by solvers that read circuit results rather than build them, such as
!> CircuitsOutput. In order of preference:
!>   1. the model built on this solver's declared host, which is the way to be
!>      explicit when a run has more than one circuit solver,
!>   2. the only circuit model there is, which covers every existing case file,
!>   3. the one currently active, which is whichever circuit solver ran last.
!------------------------------------------------------------------------------
  FUNCTION ResolveCircuitModel(Solver,Caller) RESULT (Ckt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t) :: Solver
    CHARACTER(LEN=*) :: Caller
    TYPE(CircuitModel_t), POINTER :: Ckt
    TYPE(Solver_t), POINTER :: Host
    INTEGER :: i, j, cnt
    LOGICAL :: Explicit

    Host => FindCircuitHost(Solver,Explicit,Caller)
    IF( ASSOCIATED(Host) ) THEN
      Ckt => GetCircuitModelOfASolver(Host)
      IF( ASSOCIATED(Ckt) ) RETURN
      ! Declared, but nothing has been built on that solver. Worth saying so
      ! rather than quietly reporting on some other circuit.
      IF( Explicit ) THEN
        CALL Fatal(Caller,'No circuits have been built on solver '//&
            I2S(Host % SolverId))
      END IF
    END IF

    IF( ASSOCIATED(CurrentModel % CircuitModels) ) THEN
      cnt = 0
      j = 0
      DO i=1,SIZE(CurrentModel % CircuitModels)
        IF( CurrentModel % CircuitModels(i) % SolverId == 0 ) CYCLE
        cnt = cnt + 1
        j = i
      END DO
      IF( cnt == 1 ) THEN
        Ckt => CurrentModel % CircuitModels(j)
        RETURN
      END IF
      IF( cnt > 1 ) THEN
        CALL Info(Caller,'Several circuit solvers exist, using the one that ran last. '//&
            'Give "Master Solver" to be explicit.',Level=5)
      END IF
    END IF

    Ckt => CurrentModel % CircuitModel
    IF(.NOT. ASSOCIATED(Ckt) ) CALL Fatal(Caller,'No circuit model to work on!')
!------------------------------------------------------------------------------
  END FUNCTION ResolveCircuitModel
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The circuit model that holds the circuit the given component belongs to.
!>
!> Consumers on the FEM side reach the circuit state by component rather than by
!> solver - CalcFields asks for a component's current and area - and a component
!> is wired into the circuits of exactly one circuit solver. Returns null when
!> nothing claims it, which the callers report as "no circuits".
!------------------------------------------------------------------------------
  FUNCTION GetCircuitModelOfComponent(CompId) RESULT (Ckt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CompId
    TYPE(CircuitModel_t), POINTER :: Ckt
    TYPE(Circuit_t), POINTER :: Circuit
    INTEGER :: i, p, j

    Ckt => NULL()
    IF(.NOT. ASSOCIATED(CurrentModel % CircuitModels) ) RETURN

    DO i=1,SIZE(CurrentModel % CircuitModels)
      IF( CurrentModel % CircuitModels(i) % SolverId == 0 ) CYCLE
      IF(.NOT. ASSOCIATED(CurrentModel % CircuitModels(i) % Circuits) ) CYCLE
      DO p=1,CurrentModel % CircuitModels(i) % n_Circuits
        Circuit => CurrentModel % CircuitModels(i) % Circuits(p)
        IF(.NOT. ASSOCIATED(Circuit % Components) ) CYCLE
        DO j=1,SIZE(Circuit % Components)
          IF( Circuit % Components(j) % ComponentId /= CompId ) CYCLE
          Ckt => CurrentModel % CircuitModels(i)
          RETURN
        END DO
      END DO
    END DO
!------------------------------------------------------------------------------
  END FUNCTION GetCircuitModelOfComponent
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Release everything one circuit model allocated and invalidate its caches.
!>
!> Ownership matters here, since much of what a component points at is borrowed:
!>   owned    - Ckt % Circuits(:) and, per circuit, ComponentIds, Perm, names,
!>              source, A, B, Mre, Mim, CircuitVariables(:), Components(:); per
!>              circuit variable, A, B, Mre, Mim, SourceRe, SourceIm; per
!>              component, the deferred length CoilType and ComponentType; and
!>              Ckt % CircuitMatrix, but only while the A solver matrix still
!>              aliases it as its AddMatrix - see below.
!>   borrowed - Comp % BodyIds and Comp % ElBoundaries, which come straight from
!>              ListGetIntegerArray and belong to the value lists; Comp % ivar
!>              and vvar, which point into CircuitVariables; Cvar % Component,
!>              which points into Components; and every Solver pointer.
!> The borrowed ones are only nullified. Circuit % Area is in the type but is
!> never allocated, hence the guard.
!>
!> The container itself survives, so that Model % CircuitModel and the solver
!> binding stay valid; only its contents go. It draws a fresh generation, which
!> is what invalidates the caches keyed on CircuitsGeneration().
!------------------------------------------------------------------------------
  SUBROUTINE FreeCircuits( UCkt )
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(CircuitModel_t), POINTER, OPTIONAL :: UCkt
    TYPE(CircuitModel_t), POINTER :: Ckt
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(CircuitVariable_t), POINTER :: Cvar
    TYPE(Solver_t), POINTER :: ASolver
    INTEGER :: p, i
    LOGICAL :: OwnMatrix

    IF( PRESENT(UCkt) ) THEN
      Ckt => UCkt
    ELSE
      Ckt => CurrentModel % CircuitModel
    END IF
    IF(.NOT. ASSOCIATED(Ckt) ) RETURN

    CALL Info('FreeCircuits','Releasing circuit structures of solver: '//&
        I2S(Ckt % SolverId),Level=7)

    ! The A solver matrix aliases the circuit matrix, so break that before the
    ! matrix goes away or it is left dangling.
    !
    ! The alias is also what says whether the matrix is still ours to free.
    ! FreeMatrix() descends into AddMatrix, so whoever frees the A solver matrix
    ! frees the circuit matrix with it - SwapMesh() does exactly that when the
    ! mesh is replaced under a running circuit solver, and Circuits_MatrixInit()
    ! does it for a circuit matrix that came out with no rows. Both leave
    ! Ckt % CircuitMatrix pointing at released memory, and both are seen here as
    ! an A solver matrix that no longer aliases it, so the free below is skipped
    ! rather than done a second time.
    OwnMatrix = .FALSE.
    ASolver => Ckt % ASolver
    IF( ASSOCIATED(ASolver) .AND. ASSOCIATED(Ckt % CircuitMatrix) ) THEN
      IF( ASSOCIATED(ASolver % Matrix) ) THEN
        OwnMatrix = ASSOCIATED(ASolver % Matrix % AddMatrix, Ckt % CircuitMatrix)
        ! The AddMatrix may also be a copy of the circuit matrix merged with the
        ! global dofs of "Constant" conditions (see BoundaryConditionUtils). The
        ! copy has the circuit matrix as its Parent and is released here.
        IF( .NOT. OwnMatrix .AND. ASSOCIATED(ASolver % Matrix % AddMatrix) ) THEN
          IF( ASSOCIATED(ASolver % Matrix % AddMatrix % Parent, Ckt % CircuitMatrix) ) THEN
            ASolver % Matrix % AddMatrix % Parent => NULL()
            CALL FreeMatrix( ASolver % Matrix % AddMatrix )
            OwnMatrix = .TRUE.
          END IF
        END IF
        IF( OwnMatrix ) ASolver % Matrix % AddMatrix => NULL()
      END IF
    END IF

    IF( ASSOCIATED(Ckt % Circuits) ) THEN
      DO p=1,Ckt % n_Circuits
        Circuit => Ckt % Circuits(p)

        IF( ASSOCIATED(Circuit % CircuitVariables) ) THEN
          DO i=1,SIZE(Circuit % CircuitVariables)
            Cvar => Circuit % CircuitVariables(i)
            IF( ALLOCATED(Cvar % A) ) DEALLOCATE(Cvar % A)
            IF( ALLOCATED(Cvar % B) ) DEALLOCATE(Cvar % B)
            IF( ALLOCATED(Cvar % Mre) ) DEALLOCATE(Cvar % Mre)
            IF( ALLOCATED(Cvar % Mim) ) DEALLOCATE(Cvar % Mim)
            IF( ALLOCATED(Cvar % SourceRe) ) DEALLOCATE(Cvar % SourceRe)
            IF( ALLOCATED(Cvar % SourceIm) ) DEALLOCATE(Cvar % SourceIm)
            IF( ALLOCATED(Cvar % EqVarIds) ) DEALLOCATE(Cvar % EqVarIds)
            Cvar % Component => NULL()          ! borrowed
          END DO
        END IF

        IF( ASSOCIATED(Circuit % Components) ) THEN
          DO i=1,SIZE(Circuit % Components)
            Comp => Circuit % Components(i)
            IF( ALLOCATED(Comp % CoilType) ) DEALLOCATE(Comp % CoilType)
            IF( ALLOCATED(Comp % ComponentType) ) DEALLOCATE(Comp % ComponentType)
            Comp % BodyIds => NULL()            ! borrowed from a value list
            Comp % ElBoundaries => NULL()       ! borrowed from a value list
            Comp % ivar => NULL()               ! points into CircuitVariables
            Comp % vvar => NULL()               ! points into CircuitVariables
            IF( ALLOCATED(Comp % ElemIdx) ) DEALLOCATE(Comp % ElemIdx)
            IF( ALLOCATED(Comp % BCElemIdx) ) DEALLOCATE(Comp % BCElemIdx)
          END DO
          DEALLOCATE(Circuit % Components)
          Circuit % Components => NULL()
        END IF

        IF( ASSOCIATED(Circuit % CircuitVariables) ) THEN
          DEALLOCATE(Circuit % CircuitVariables)
          Circuit % CircuitVariables => NULL()
        END IF

        IF( ALLOCATED(Circuit % ComponentIds) ) DEALLOCATE(Circuit % ComponentIds)
        IF( ALLOCATED(Circuit % Perm) ) DEALLOCATE(Circuit % Perm)
        IF( ALLOCATED(Circuit % names) ) DEALLOCATE(Circuit % names)
        IF( ALLOCATED(Circuit % source) ) DEALLOCATE(Circuit % source)
        IF( ALLOCATED(Circuit % A) ) DEALLOCATE(Circuit % A)
        IF( ALLOCATED(Circuit % B) ) DEALLOCATE(Circuit % B)
        IF( ALLOCATED(Circuit % Mre) ) DEALLOCATE(Circuit % Mre)
        IF( ALLOCATED(Circuit % Mim) ) DEALLOCATE(Circuit % Mim)
        IF( ALLOCATED(Circuit % Area) ) DEALLOCATE(Circuit % Area)

        Circuit % ASolver => NULL()             ! borrowed
        Circuit % n = 0
        Circuit % n_comp = 0
        Circuit % UsePerm = .FALSE.
      END DO

      DEALLOCATE(Ckt % Circuits)
    END IF
    Ckt % Circuits => NULL()

    IF( OwnMatrix ) CALL FreeMatrix(Ckt % CircuitMatrix)
    Ckt % CircuitMatrix => NULL()

    Ckt % n_Circuits = 0
    Ckt % Circuit_tot_n = 0
    Ckt % Harmonic = .FALSE.
    Ckt % ASolver => NULL()                     ! borrowed

    IF( ALLOCATED(Ckt % Crt) ) DEALLOCATE(Ckt % Crt)
    IF( ALLOCATED(Ckt % CrtPrev) ) DEALLOCATE(Ckt % CrtPrev)
    Ckt % CrtHist = 0
    IF( ALLOCATED(Ckt % MultName) ) DEALLOCATE(Ckt % MultName)
    Ckt % Tstep = -1
    Ckt % Parallel = .FALSE.

    ! Invalidate every cached value keyed on this instance, and forget what was
    ! built. A fresh ticket rather than an increment, so that the number stays
    ! unique across instances.
    Ckt % Generation = NewCircuitsGeneration()
    Ckt % BuiltNm = -1
    Ckt % BuiltTotN = -1
    Ckt % BuiltMesh => NULL()
!------------------------------------------------------------------------------
  END SUBROUTINE FreeCircuits
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Remember what the circuit structures were built against.
!------------------------------------------------------------------------------
  SUBROUTINE CircuitsRecordBuild()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(CircuitModel_t), POINTER :: Ckt
    TYPE(Solver_t), POINTER :: ASolver

    Ckt => CurrentModel % CircuitModel
    IF(.NOT. ASSOCIATED(Ckt)) RETURN

    ASolver => Ckt % ASolver
    IF(.NOT. ASSOCIATED(ASolver)) RETURN

    Ckt % BuiltNm = ASolver % Matrix % NumberOfRows
    Ckt % BuiltTotN = Ckt % Circuit_tot_n
    Ckt % BuiltMesh => ASolver % Mesh

    CALL Info('CircuitsRecordBuild','Circuit structures built for '//I2S(Ckt % BuiltNm)//&
        ' matrix rows and '//I2S(Ckt % BuiltTotN)//' circuit dofs',Level=8)
!------------------------------------------------------------------------------
  END SUBROUTINE CircuitsRecordBuild
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Refuse to assemble into circuit structures that no longer fit the problem.
!>
!> Every circuit row is addressed as an offset from the number of rows of the A
!> solver matrix, and CircuitMatrix is sized nm + Circuit_tot_n once, in
!> Circuits_MatrixInit(). The whole package is then built exactly once, behind
!> saved flags, and never rebuilt - so if the A solver matrix or the mesh is
!> replaced underneath it (adaptivity, remeshing, a restart, a second mesh) the
!> row indices silently address the wrong rows.
!>
!> When that is detected the instance is torn down through FreeCircuits(), which
!> also draws a new generation and so invalidates every cached value keyed on it.
!> The caller then falls into its own build path again on this same entry.
!------------------------------------------------------------------------------
  SUBROUTINE CircuitsCheckStale()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(CircuitModel_t), POINTER :: Ckt
    TYPE(Solver_t), POINTER :: ASolver
    INTEGER :: nm
    LOGICAL :: Stale
    CHARACTER(*), PARAMETER :: Caller = 'CircuitsCheckStale'

    Ckt => CurrentModel % CircuitModel
    IF(.NOT. ASSOCIATED(Ckt)) RETURN
    IF( Ckt % BuiltNm < 0 ) RETURN   ! nothing built yet

    ASolver => Ckt % ASolver
    IF(.NOT. ASSOCIATED(ASolver)) RETURN

    Stale = .FALSE.

    nm = ASolver % Matrix % NumberOfRows
    IF( nm /= Ckt % BuiltNm ) THEN
      CALL Info(Caller,'The circuit equations were built for '//I2S(Ckt % BuiltNm)//&
          ' matrix rows but the solver now has '//I2S(nm),Level=5)
      Stale = .TRUE.
    END IF

    IF( ASSOCIATED(Ckt % BuiltMesh) .AND. ASSOCIATED(ASolver % Mesh) ) THEN
      IF( .NOT. ASSOCIATED(Ckt % BuiltMesh, ASolver % Mesh) ) THEN
        CALL Info(Caller,'The A solver mesh is not the one the circuits were built on',Level=5)
        Stale = .TRUE.
      END IF
    END IF

    IF( .NOT. Stale ) RETURN

    CALL Info(Caller,'Circuit structures no longer fit the problem, rebuilding them',Level=4)
    CALL FreeCircuits()
!------------------------------------------------------------------------------
  END SUBROUTINE CircuitsCheckStale
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION GetCircuitModelDepth() RESULT (Depth)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(Valuelist_t), POINTER :: simulation
    REAL(KIND=dp) :: depth
    LOGICAL :: Found, CSymmetry, Parallel
    INTEGER :: NoSlices

    CSymmetry = ( CurrentCoordinateSystem() == AxisSymmetric .OR. &
      CurrentCoordinateSystem() == CylindricSymmetric )

    simulation => GetSimulation()
    depth = GetConstReal(simulation, 'Circuit Model Depth', Found)

    IF( Found ) THEN
      NoSlices = ListGetInteger(simulation,'Number of Slices',Found)
      IF(NoSlices > 1) THEN
        IF( CurrentModel % Solver % Parallel ) depth = depth / NoSlices
      END IF
    ELSE
      depth = 1._dp
      IF (CSymmetry) depth = 2._dp * pi
    END IF

!------------------------------------------------------------------------------
  END FUNCTION GetCircuitModelDepth
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Is the mesh really split over the partitions?
!>
!> Not the same question as Solver % Parallel, which says whether the linear
!> system is solved in parallel. With "Number of Slices" or parallel timestepping
!> every partition holds the whole mesh, and "Enforce Parallel" then makes the
!> linear system parallel while every element still exists on every partition.
!> Anything integrated over elements - an electrode area, a coil resistance, an
!> element count - is a partial sum only when this is true, and reducing it when
!> it is false multiplies the result by the number of partitions.
!------------------------------------------------------------------------------
  FUNCTION CircuitsPartitionedMesh() RESULT (Partitioned)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    LOGICAL :: Partitioned
    TYPE(Mesh_t), POINTER :: Mesh

    Partitioned = ( ParEnv % PEs > 1 )
    IF( .NOT. Partitioned ) RETURN

    Mesh => CurrentModel % Mesh
    IF( ASSOCIATED(CurrentModel % Solver) ) THEN
      IF( ASSOCIATED(CurrentModel % Solver % Mesh) ) Mesh => CurrentModel % Solver % Mesh
    END IF
    IF( ASSOCIATED(Mesh) ) Partitioned = .NOT. Mesh % SingleMesh
!------------------------------------------------------------------------------
  END FUNCTION CircuitsPartitionedMesh
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  FUNCTION GetComponentVoltageFactor(CompInd) RESULT (VoltageFactor)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    INTEGER :: CompInd
    REAL(KIND=dp) :: VoltageFactor
    TYPE(Valuelist_t), POINTER :: CompParams
    LOGICAL :: Found

    CompParams => CurrentModel % Components(CompInd) % Values
    IF (.NOT. ASSOCIATED(CompParams)) CALL Fatal ('GetComponentVoltageFactor',&
                                                        'Component parameters not found')
    VoltageFactor = GetConstReal(CompParams, 'Circuit Equation Voltage Factor', Found)
    IF (.NOT. Found) VoltageFactor = 1._dp
!------------------------------------------------------------------------------
  END FUNCTION GetComponentVoltageFactor
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION GetComponentParams(Element) RESULT (ComponentParams)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    INTEGER :: i
    TYPE(Element_t) :: Element
    TYPE(Valuelist_t), POINTER :: ComponentParams, EntityParams
    LOGICAL :: Found

    EntityParams => GetBC(Element)
    IF (.NOT. ASSOCIATED(EntityParams)) THEN

      EntityParams => GetBodyParams( Element )
      IF (.NOT. ASSOCIATED(EntityParams)) CALL Fatal ('GetCompParams', 'Body Parameters not found')

    END IF

    i = GetInteger(EntityParams, 'Component', Found)

    IF (.NOT. Found) THEN
      ComponentParams => Null()
    ELSE
      ComponentParams => CurrentModel % Components(i) % Values
    END IF

!------------------------------------------------------------------------------
  END FUNCTION GetComponentParams
!------------------------------------------------------------------------------


! Get the current associated to the component from the solution of the
! constraint problem having lagrange multiplier vector.
!------------------------------------------------------------------------------
  FUNCTION GetComponentCurrent(CompId,Found) RESULT ( Curr )
    INTEGER :: CompId
    LOGICAL :: Found
    COMPLEX(KIND=dp) :: Curr

    INTEGER :: i,j
    TYPE(CircuitVariable_t), POINTER :: iVar
    TYPE(Variable_t), POINTER :: LagrangeVar
    REAL(KIND=dp) :: CurrIm, CurrRe
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(CircuitModel_t), POINTER :: Ckt
    CHARACTER(LEN=MAX_NAME_LEN) :: str

    Found = .FALSE.
    Curr = 0.0_dp

    ! By component rather than through the active model: the callers are on the
    ! FEM side, where the circuit solver that owns this component need not be
    ! the one that ran last.
    Ckt => GetCircuitModelOfComponent(CompId)
    IF(.NOT. ASSOCIATED(Ckt) ) RETURN
    IF(Ckt % n_Circuits == 0) RETURN

    CurrRe = 0.0_dp
    CurrIm = 0.0_dp

    DO i = 1, Ckt % n_Circuits
      Circuit => Ckt % Circuits(i)

      str = LagrangeMultiplierName( Ckt % ASolver )
      LagrangeVar => VariableGet( CurrentModel % Mesh % Variables, str, ThisOnly = .TRUE.)
      IF(.NOT. ASSOCIATED(LagrangeVar) ) RETURN

      DO j = 1, SIZE(Circuit % Components)
        ivar => Circuit % Components(j) % ivar
        IF(.NOT. ASSOCIATED(ivar)) CYCLE
        IF(.NOT. iVar % isIvar ) CYCLE
        IF(iVar % BodyId /= CompId ) CYCLE
        IF(iVar % ValueId > 0 ) THEN
          Found = .TRUE.
          CurrRe = LagrangeVar % Values(iVar % ValueId)
        END IF
        ! Guarded on the circuit being harmonic, not just on the index looking
        ! plausible: ImValueId is only ever assigned for a harmonic circuit, so
        ! for a transient one this used to branch on uninitialized memory, and
        ! when that happened to be a valid index it read the real current as the
        ! imaginary part. A transient current is real by construction.
        IF( Circuit % Harmonic .AND. iVar % ImValueId > 0 ) THEN
          CurrIm = LagrangeVar % Values(iVar % ImValueId)
        END IF
        IF(Found) EXIT
      END DO
      IF(Found) EXIT
    END DO

    IF(.NOT. Found) THEN
      CALL Fatal('GetComponentCurrent','Got circuits but no current for component: '//I2S(CompId))
    END IF

    !PRINT *,'Curr:',CompId,CurrRe,CurrIm
    Curr = CMPLX(CurrRe,CurrIm,KIND=dp)

  END FUNCTION GetComponentCurrent


  ! Get the current associated to the component from the solution of the
! constraint problem having lagrange multiplier vector.
!------------------------------------------------------------------------------
  FUNCTION GetComponentArea(CompId,Found) RESULT ( Area )
    INTEGER :: CompId
    LOGICAL :: Found
    REAL(KIND=dp) :: Area

    INTEGER :: i,j
    TYPE(CircuitVariable_t), POINTER :: iVar
    TYPE(Variable_t), POINTER :: LagrangeVar
    REAL(KIND=dp) :: CurrIm, CurrRe
    TYPE(Circuit_t), POINTER :: Circuit
    CHARACTER(LEN=MAX_NAME_LEN) :: str
    LOGICAL :: GotComp
    TYPE(CircuitModel_t), POINTER :: Ckt

    Found = .FALSE.
    GotComp = .FALSE.
    Area = 0.0_dp

    ! By component, as in GetComponentCurrent().
    Ckt => GetCircuitModelOfComponent(CompId)
    IF(.NOT. ASSOCIATED(Ckt) ) RETURN
    IF(Ckt % n_Circuits == 0) RETURN

    DO i = 1, Ckt % n_Circuits
      Circuit => Ckt % Circuits(i)
      DO j = 1, SIZE(Circuit % Components)
        ivar => Circuit % Components(j) % ivar
        IF(.NOT. ASSOCIATED(ivar)) CYCLE
        IF(iVar % BodyId /= CompId ) CYCLE

        GotComp = .TRUE.
        Area = Circuit % Components(j) % ElArea

        ! ElArea is only computed for the coil types that need it, so a zero here
        ! means "this component has no electrode area", not "the area is zero".
        ! Report that through Found rather than returning a number the caller
        ! cannot use - it is only ever wanted for optional postprocessing, so it
        ! is not worth aborting the run over.
        Found = ( Area > 0.0_dp )
        IF( .NOT. Found ) THEN
          CALL Warn('GetComponentArea','No electrode area for component '&
              //I2S(CompId)//' of coil type: '//TRIM(Circuit % Components(j) % CoilType))
        END IF
        EXIT
      END DO
      IF(GotComp) EXIT
    END DO

    IF(.NOT. GotComp) THEN
      CALL Fatal('GetComponentArea','Got circuits but no area for component: '//I2S(CompId))
    END IF

  END FUNCTION GetComponentArea


!------------------------------------------------------------------------------
  FUNCTION GetComponentId(Element) RESULT (ComponentId)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    INTEGER :: ComponentId
    TYPE(Element_t) :: Element
    TYPE(Valuelist_t), POINTER :: BodyParams
    LOGICAL :: Found

    BodyParams => GetBodyParams( Element )
    IF (.NOT. ASSOCIATED(BodyParams)) CALL Fatal ('GetCompParams', 'Body Parameters not found')

    ComponentId = GetInteger(BodyParams, 'Component', Found)

!------------------------------------------------------------------------------
  END FUNCTION GetComponentId
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE GetWPotential(Wbase)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: Wbase(:)

    CALL GetLocalSolution(Wbase,'W Potential')
    IF(.NOT. ANY(Wbase/=0._dp)) CALL GetLocalSolution(Wbase,'W')
!------------------------------------------------------------------------------
  END SUBROUTINE GetWPotential
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE GetWPotentialVar(pVar, Quiet)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(Variable_t), POINTER :: pVar
    !> Probe only: the caller reports the missing field itself, or does not need
    !> one. The warning is for the assembly routines, which cannot do their job
    !> without the field; a caller that only asks what is there would turn it
    !> into noise in every case that legitimately has no "W" - every 2D case,
    !> among others.
    LOGICAL, OPTIONAL :: Quiet
    LOGICAL :: Silent

    Silent = .FALSE.
    IF( PRESENT(Quiet) ) Silent = Quiet

    pVar => VariableGet( CurrentModel % Mesh % Variables,'W Potential')
    IF(.NOT. ASSOCIATED(pVar) ) THEN
      pVar => VariableGet( CurrentModel % Mesh % Variables,'W')
    END IF
    IF(ASSOCIATED(pVar)) THEN
      CALL Info('GetWPotentialVar','Using gradient of field to define direction: '&
          //TRIM(pVar % Name),Level=7)
    ELSE IF( .NOT. Silent ) THEN
      CALL Warn('GetWPotentialVar','Could not obtain variable for potential "W"')
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE GetWPotentialVar
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Nodal direction potential of a coil component, normalized so that grad of it
! has a circulation of size one along every current path of the coil.
! Open coil: the electrode potential W of WPotentialSolver. Closed coil (a full
! ring, no electrodes, no single valued W): the CoilSolver cut potential, which
! is CoilPot or CoilPotB depending on PotSelect exactly as in the CoilSolver's
! own LocalFluxMatrix, negated and divided by the size of the multiplier
! ScalePotential applied to it. Positive component current then follows the
! gradient of the scaled cut potential, whatever the sign of the multiplier;
! the size of the circulation is as before.
! CurlFree, for a closed solid coil where UseCurlFreeWBase allows it: CoilPot alone,
! constant in the element layer of its cut. Its gradient has no curl on the mesh and
! circulates by exactly one.
!------------------------------------------------------------------------------
  SUBROUTINE GetCoilWBase(Element, nn, CompParams, Wbase, Wpot, CurlFree)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    INTEGER :: nn
    TYPE(ValueList_t), POINTER :: CompParams
    REAL(KIND=dp) :: Wbase(:)
    TYPE(Variable_t), POINTER, OPTIONAL :: Wpot
    LOGICAL, OPTIONAL :: CurlFree

    TYPE(Variable_t), POINTER, SAVE :: PotVarA => NULL(), PotVarB => NULL(), &
        PotSelect => NULL()
    INTEGER, SAVE :: MyGen = -1
    TYPE(Variable_t), POINTER :: PotVar
    INTEGER, POINTER :: NodeIndexes(:)
    REAL(KIND=dp) :: Mult, Circ
    INTEGER :: i, j
    LOGICAL :: Found, UseB, OnePot
    CHARACTER(*), PARAMETER :: Caller = 'GetCoilWBase'
!------------------------------------------------------------------------------

    IF( .NOT. ListGetLogical( CompParams,'Coil Closed', Found ) ) THEN
      IF( PRESENT( Wpot ) ) THEN
        IF( ASSOCIATED( Wpot ) ) THEN
          CALL GetLocalSolution( Wbase, UElement=Element, UVariable=Wpot, Found=Found )
          RETURN
        END IF
      END IF
      CALL GetWPotential( Wbase )
      RETURN
    END IF

    ! Re-fetched when the circuit model is rebuilt (e.g. on a new mesh), as the
    ! other cached variables of the package, see CircuitsGeneration().
    IF( MyGen /= CircuitsGeneration() ) THEN
      MyGen = CircuitsGeneration()
      PotVarA => VariableGet( CurrentModel % Mesh % Variables,'CoilPot' )
      PotVarB => VariableGet( CurrentModel % Mesh % Variables,'CoilPotB' )
      PotSelect => VariableGet( CurrentModel % Mesh % Variables,'PotSelect' )
    END IF

    IF( .NOT. ( ASSOCIATED(PotVarA) .AND. ASSOCIATED(PotVarB) .AND. &
        ASSOCIATED(PotSelect) ) ) CALL Fatal(Caller,&
        'closed coil component needs the CoilSolver with Coil Closed')

    NodeIndexes => Element % NodeIndexes

    ! Why: the vector potential of a solid conductor takes up any part of W that is a
    ! gradient, so W may be rough, as at the cut layer here, but must have no curl.
    ! Before: the two branches below also for a solid coil. They come from two solves,
    ! and the small difference of their gradients where they meet has a curl: it drove
    ! eddy currents in proportion to the coil voltage. Loss of the ring with a core in
    ! circuits_harmonic_massive_closed: +0.5 % at 50 Hz, +19 % at 10 kHz, 18 times at
    ! 100 kHz. Limits: those of UseCurlFreeWBase, and not for the DC resistance, in
    ! which the cut layer would be missing (Add_massive).
    OnePot = .FALSE.
    IF( PRESENT( CurlFree ) ) OnePot = CurlFree

    ! Same branch as the CoilSolver's LocalFluxMatrix: the cut of CoilPotB is
    ! elsewhere, so it is the smooth branch where PotSelect marks it.
    UseB = .NOT. OnePot
    DO i=1,nn
      j = PotSelect % Perm( NodeIndexes(i) )
      IF( j == 0 ) CALL Fatal(Caller,&
          'closed coil component needs the CoilSolver with Coil Closed')
      IF( PotSelect % Values(j) <= 0.0_dp ) THEN
        UseB = .FALSE.
        EXIT
      END IF
    END DO

    IF( UseB ) THEN
      PotVar => PotVarB
      Mult = ListGetConstReal( CompParams,'Coil Potential Multiplier B', Found )
    ELSE
      PotVar => PotVarA
      Mult = ListGetConstReal( CompParams,'Coil Potential Multiplier', Found )
    END IF

    IF( .NOT. Found .OR. Mult == 0.0_dp ) CALL Fatal(Caller,&
        'closed coil component needs the CoilSolver with Coil Closed')

    ! The cut potential jumps by 1 but does not circulate by 1. The keyword is
    ! absent only while ComputeCoilCirculation is measuring that difference.
    ! One potential without its cut layer circulates by the jump itself.
    Circ = ListGetConstReal( CompParams,'Coil Circulation', Found )
    IF( Found .AND. .NOT. OnePot ) Mult = Mult * Circ

    ! Why: positive current runs along -grad W, while the CoilSolver's current
    ! (what a closed stranded coil with 'Coil Use W Vector' follows) runs along
    ! +grad of the scaled potential. Before: W = potential / signed multiplier,
    ! the unscaled potential, so with a positive multiplier every closed coil
    ! that takes its direction from W (massive, foil winding, foil sheet, flat
    ! wire) ran against such a stranded coil.
    ! Limits: a negative current density with 'Normalize Coil Current' (given
    ! as 'Desired Current Density', or following from a negative 'Desired Coil
    ! Current' with 'Coil Cross Section') still reverses the CoilSolver's
    ! current. A given 'Foil Winding Use J Vector' field is not turned with W
    ! and must agree with the new grad W. A model that reversed 'Coil Normal'
    ! to make up for the old sense must take that back.
    DO i=1,nn
      j = PotVar % Perm( NodeIndexes(i) )
      IF( j == 0 ) CALL Fatal(Caller,&
          'closed coil component needs the CoilSolver with Coil Closed')
      Wbase(i) = -PotVar % Values(j) / ABS(Mult)
    END DO

    ! The nodes of the cut layer are pinned to 0 on one side of it and to 1 on the other.
    IF( OnePot ) THEN
      IF( MAXVAL( Wbase(1:nn) ) - MINVAL( Wbase(1:nn) ) > 0.99_dp ) Wbase(1:nn) = 0.0_dp
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE GetCoilWBase
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Whether a closed solid coil takes the curl free field of GetCoilWBase. Only an
! induced field takes up the rough part of it, so not a static one. In transient
! CalcFields forms E with the first difference of A, which leaves some of that part
! in E if the solver steps with order 2 and above (also the default of BDF): there the
! joined field stays, and with it the loss that is too high. Limit: A has to be free in
! the coil. With A {e} = 0 on a face of it, "Use Lagrange Gauge" in transient or a
! Helmholtz projection the field in the cut layer is wrong.
!------------------------------------------------------------------------------
  FUNCTION UseCurlFreeWBase(ASolver, Transient, Omega) RESULT(CurlFree)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t) :: ASolver
    LOGICAL :: Transient, CurlFree
    REAL(KIND=dp) :: Omega
!------------------------------------------------------------------------------
    IF( ASolver % Variable % DOFs == 1 ) THEN
      CurlFree = Transient .AND. ASolver % TimeOrder == 1 .AND. ASolver % Order == 1
    ELSE
      CurlFree = ABS(Omega) > 0.0_dp
    END IF
!------------------------------------------------------------------------------
  END FUNCTION UseCurlFreeWBase
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE AddComponentsToBodyLists()
!------------------------------------------------------------------------------
    IMPLICIT NONE

    LOGICAL :: Found
    INTEGER :: i, j, k
    INTEGER, SAVE :: MyGen = -1
    ! Components and Bodies:
    ! ----------------------
    INTEGER :: BodyId, BoundaryId
    INTEGER, POINTER :: BodyAssociations(:) => Null()
    INTEGER, POINTER :: BCAssociations(:) => Null()
    TYPE(Valuelist_t), POINTER :: BodyParams, BCParams, ComponentParams

    IF (MyGen == CircuitsGeneration()) RETURN

    MyGen = CircuitsGeneration()
    DO i = 1, SIZE(CurrentModel % Components)
      ComponentParams => CurrentModel % Components(i) % Values

      IF( ListGetLogical( ComponentParams,'Passive Component', Found ) ) CYCLE

      IF (.NOT. ASSOCIATED(ComponentParams)) CALL Fatal ('AddComponentsToBodyList', &
                                                         'Component parameters not found!')
      BodyAssociations => ListGetIntegerArray(ComponentParams, 'Body', Found)

      IF (.NOT. Found) BodyAssociations => ListGetIntegerArray(ComponentParams, 'Master Bodies', Found)

      IF (.NOT. Found) BCAssociations => ListGetIntegerArray(ComponentParams, 'Master BCs', Found)

      IF (.NOT. Found) CYCLE

      IF (ASSOCIATED(BodyAssociations)) THEN
        DO j = 1, SIZE(BodyAssociations)
          BodyId = BodyAssociations(j)
          BodyParams => CurrentModel % Bodies(BodyId) % Values
          IF (.NOT. ASSOCIATED(BodyParams)) CALL Fatal ('AddComponentsToBodyList', &
                                                        'Body parameters not found!')
          ! Idempotent on purpose. This writes into the body's value list, which
          ! outlives the circuit package, so on a rebuild the keyword is already
          ! there from the previous build. Only a body claimed by a *different*
          ! component is the error this check is for.
          k = GetInteger(BodyParams, 'Component', Found)
          IF (Found) THEN
            IF( k /= i ) CALL Fatal ('AddComponentsToBodyList', &
                'Body '//TRIM(i2s(BodyId))//' associated to two components!')
          ELSE
            CALL listAddInteger(BodyParams, 'Component', i)
          END IF
          BodyParams => Null()
        END DO
      END IF
      IF (ASSOCIATED(BCAssociations)) THEN
        DO j = 1, SIZE(BCAssociations)
          BoundaryId = BCAssociations(j)
          BCParams => CurrentModel % BCs(BoundaryId) % Values
          IF (.NOT. ASSOCIATED(BCParams)) CALL Fatal ('AddComponentsToBodyList', &
                         'Boundary Condition parameters not found!')

          ! Idempotent for the same reason as the body branch above.
          k = GetInteger(BCParams, 'Component', Found)

          IF (Found) THEN
            IF( k /= i ) CALL Fatal ('AddComponentsToBodyList', &
                'Boundary Condition '//TRIM(i2s(BoundaryId))//' associated to two components!')
          ELSE
            CALL ListAddInteger(BCParams, 'Component', i)
          END IF
          BCParams => Null()
        END DO
      END IF
      BodyAssociations => Null()
      BCAssociations => Null()
    END DO

    DO i = 1, CurrentModel % NumberOfBodies
      BodyParams => CurrentModel % Bodies(i) % Values
      IF (.NOT. ASSOCIATED(BodyParams)) CALL Fatal ('AddComponentsToBodyList', &
                          'Body parameters not found!')
      j = GetInteger(BodyParams, 'Component', Found)
      IF (.NOT. Found) CYCLE

      WRITE(Message,'(A)') '"Body '//TRIM(I2S(i))//'" associated to "Component '//TRIM(I2S(j))//'"'
      CALL Info('AddComponentsToBodyList',Message,Level=5)
      BodyParams => Null()
    END DO

    DO i = 1, CurrentModel % NumberOfBCs
      BCParams => CurrentModel % BCs(i) % Values
      IF (.NOT. ASSOCIATED(BCParams)) CALL Fatal ('AddComponentsToBodyList', &
                  'Boundary Condition parameters not found!')
      j = GetInteger(BCParams, 'Component', Found)
      IF (.NOT. Found) CYCLE

      WRITE(Message,'(A)') '"Boundary Condition '//TRIM(I2S(i))// &
          '" associated to "Component '//TRIM(I2S(j))//'"'
      CALL Info('AddComponentsToBodyList',Message,Level=5)
      BCParams => Null()
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE AddComponentsToBodyLists
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE CheckComponentVariables()
!------------------------------------------------------------------------------
    IMPLICIT NONE

    LOGICAL :: Found
    INTEGER :: i, j, k
    INTEGER, SAVE :: MyGen = -1
    TYPE(Valuelist_t), POINTER :: ComponentParams
    CHARACTER(LEN=MAX_NAME_LEN) :: CoilType, VarName

    IF (MyGen == CircuitsGeneration()) RETURN
    IF(CurrentModel % NumberOfComponents == 0) RETURN

    MyGen = CircuitsGeneration()

    j = 0
    DO i = 1, CurrentModel % NumberOfComponents
      ComponentParams => CurrentModel % Components(i) % Values
      IF( ListGetLogical( ComponentParams,'Passive Component', Found ) ) CYCLE
      CoilType = GetString(ComponentParams, 'Coil Type', Found)
      IF(.NOT. Found) CYCLE

      SELECT CASE (CoilType)
      CASE ('stranded')
        VarName = 'Circuit Current Variable Id'
      CASE ('massive','foil winding','flat wire','foil sheet')
        VarName = 'Circuit Voltage Variable Id'
      CASE DEFAULT
        CYCLE
      END SELECT

      ! The keyword is written by AddComponentValuesToLists(), which only walks
      ! the components that a circuit actually refers to. Its absence therefore
      ! means this component has a coil type but is not wired into any circuit.
      IF(.NOT. ListCheckPresent(ComponentParams, VarName) ) THEN
        CALL Warn('CheckComponentVariables','Component '//I2S(i)//' has a coil type but is '//&
            'not used by any circuit, so it has no: '//TRIM(VarName))
        j = j + 1
      END IF
    END DO

    IF(j > 0) THEN
      CALL Warn('CheckComponentVariables','Could not find variables for '//I2S(j)//' coils!')
      ! Only an abort when there is one circuit solver, i.e. when "not used by
      ! any circuit" is something this check can actually conclude. With several
      ! of them the components are wired up one circuit solver at a time, and
      ! the ones belonging to a solver that has not built yet look exactly like
      ! the ones belonging to no circuit at all. Rather than guess at when the
      ! last one has been through, say what was seen and carry on.
      IF( CircuitModelCount() > 1 ) THEN
        CALL Warn('CheckComponentVariables','This run has '//I2S(CircuitModelCount())//&
            ' circuit solvers, so these may yet be picked up by another one')
      ELSE
        CALL Fatal('CheckComponentVariables','Check your circuit settings!')
      END IF
    END IF

  END SUBROUTINE CheckComponentVariables



!------------------------------------------------------------------------------
  FUNCTION GetComponentBodyIds(Id) RESULT (BodyIds)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    LOGICAL :: Found
    INTEGER :: Id
    INTEGER, POINTER :: BodyIds(:)
    TYPE(Valuelist_t), POINTER :: ComponentParams

    ComponentParams => CurrentModel % Components(Id) % Values

    IF (.NOT. ASSOCIATED(ComponentParams)) CALL Fatal ('GetComponentBodyIds', &
                      'Component parameters not found!')
    BodyIds => ListGetIntegerArray(ComponentParams, 'Body', Found)
    IF (.NOT. Found) BodyIds => ListGetIntegerArray(ComponentParams, 'Master Bodies', Found)
    IF (.NOT. Found) BodyIds => Null()

!------------------------------------------------------------------------------
  END FUNCTION GetComponentBodyIds
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION GetComponentHomogenizationBodyIds(Id) RESULT (BodyIds)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    LOGICAL :: Found
    INTEGER :: Id
    INTEGER, POINTER :: BodyIds(:)
    TYPE(Valuelist_t), POINTER :: ComponentParams

    ComponentParams => CurrentModel % Components(Id) % Values

    IF (.NOT. ASSOCIATED(ComponentParams)) CALL Fatal ('GetComponentHomogenizationBodyIds', &
                          'Component parameters not found!')
    BodyIds => ListGetIntegerArray(ComponentParams, 'Homogenization Parameters Body', Found)
    IF (.NOT. Found) BodyIds => GetComponentBodyIds(Id)

!------------------------------------------------------------------------------
  END FUNCTION GetComponentHomogenizationBodyIds
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Read one transient-homogenization ladder triplet (y0, alpha, Sigma) attached
! to a Component. The SIF keywords are
!     <name> y0          = Real ...
!     <name> alpha       = Real ...
!     <name> Sigma(n,n)  = Real ...
! where <name> is one of "Nu 11", "Nu 22", "Sigma 33". Hard-fails on any
! missing keyword; that's deliberate — silent DC fallbacks mask Python emitter
! bugs.
!------------------------------------------------------------------------------
  SUBROUTINE GetTransientHomogenizationLadder(CompParams, name, n_ladder, y0, alpha, SigmaMat)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    CHARACTER(*), INTENT(IN)   :: name
    INTEGER, INTENT(IN)        :: n_ladder
    REAL(KIND=dp), INTENT(OUT) :: y0, alpha
    REAL(KIND=dp), INTENT(OUT) :: SigmaMat(n_ladder, n_ladder)

    LOGICAL :: Found
    INTEGER :: i, j, DummyNodeIdx(1)
    REAL(KIND=dp), POINTER :: Hwrk(:,:,:)
    CHARACTER(LEN=:), ALLOCATABLE :: key
!------------------------------------------------------------------------------
    IF (.NOT. ASSOCIATED(CompParams)) CALL Fatal('GetTransientHomogenizationLadder', &
        'Component parameters not associated when reading "' // TRIM(name) // '"')

    key = TRIM(name) // ' y0'
    y0 = GetConstReal(CompParams, key, Found)
    IF (.NOT. Found) CALL Fatal('GetTransientHomogenizationLadder', &
        'Missing keyword "' // key // '" on Component (required when Transient Homogenization = True)')

    key = TRIM(name) // ' alpha'
    alpha = GetConstReal(CompParams, key, Found)
    IF (.NOT. Found) CALL Fatal('GetTransientHomogenizationLadder', &
        'Missing keyword "' // key // '" on Component (required when Transient Homogenization = True)')

    key = TRIM(name) // ' Sigma'
    Hwrk => NULL()
    DummyNodeIdx = 1
    CALL ListGetRealArray(CompParams, key, Hwrk, 1, DummyNodeIdx, Found)
    IF (.NOT. Found) CALL Fatal('GetTransientHomogenizationLadder', &
        'Missing keyword "' // key // '(n,n)" on Component (required when Transient Homogenization = True)')

    IF (SIZE(Hwrk, 1) /= n_ladder .OR. SIZE(Hwrk, 2) /= n_ladder) THEN
      CALL Fatal('GetTransientHomogenizationLadder', &
          '"' // key // '" matrix shape does not match Homogenization Ladder Order')
    END IF

    DO i = 1, n_ladder
      DO j = 1, n_ladder
        SigmaMat(i, j) = Hwrk(i, j, 1)
      END DO
    END DO

    IF (ASSOCIATED(Hwrk)) DEALLOCATE(Hwrk)
!------------------------------------------------------------------------------
  END SUBROUTINE GetTransientHomogenizationLadder
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Foster form of a homogenization ladder: y(s) = y0 + sum_k r_k/(1 + s T_k).
!> Reads '<name> Residues(N)' and '<name> Taus(N)'. For N = 1 it also accepts the
!> older triplet '<name> alpha' / '<name> Sigma(1,1)', which is the same thing
!> with r_1 = alpha and T_1 = Sigma(1,1), so existing SIFs keep working bit for
!> bit. '<name> y0' is required in both forms.
!------------------------------------------------------------------------------
  SUBROUTINE GetFosterLadder(CompParams, name, n_ladder, y0, res, taus)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    CHARACTER(*), INTENT(IN)   :: name
    INTEGER, INTENT(IN)        :: n_ladder
    REAL(KIND=dp), INTENT(OUT) :: y0
    REAL(KIND=dp), INTENT(OUT) :: res(n_ladder), taus(n_ladder)

    LOGICAL :: Found, FoundR, FoundT
    INTEGER :: k, DummyNodeIdx(1)
    REAL(KIND=dp), POINTER :: Hwrk(:,:,:)
    REAL(KIND=dp) :: SigmaMat(1,1), alpha
    CHARACTER(LEN=:), ALLOCATABLE :: key
!------------------------------------------------------------------------------
    IF (.NOT. ASSOCIATED(CompParams)) CALL Fatal('GetFosterLadder', &
        'Component parameters not associated when reading "' // TRIM(name) // '"')
    IF (n_ladder < 1 .OR. n_ladder > MaxHomogLadderOrder) CALL Fatal('GetFosterLadder', &
        'Homogenization Ladder Order must be between 1 and '//I2S(MaxHomogLadderOrder))

    key = TRIM(name) // ' y0'
    y0 = GetConstReal(CompParams, key, Found)
    IF (.NOT. Found) CALL Fatal('GetFosterLadder', 'Missing keyword "' // key // '" on Component')

    res  = 0._dp
    taus = 1._dp

    key = TRIM(name) // ' Residues'
    Hwrk => NULL(); DummyNodeIdx = 1
    CALL ListGetRealArray(CompParams, key, Hwrk, 1, DummyNodeIdx, FoundR)
    IF (FoundR) THEN
      IF (SIZE(Hwrk,1)*SIZE(Hwrk,2) /= n_ladder) CALL Fatal('GetFosterLadder', &
          '"' // key // '" does not have Homogenization Ladder Order entries')
      DO k = 1, n_ladder
        IF (SIZE(Hwrk,1) >= k) THEN
          res(k) = Hwrk(k,1,1)
        ELSE
          res(k) = Hwrk(1,k,1)
        END IF
      END DO
      DEALLOCATE(Hwrk)
    END IF

    key = TRIM(name) // ' Taus'
    Hwrk => NULL()
    CALL ListGetRealArray(CompParams, key, Hwrk, 1, DummyNodeIdx, FoundT)
    IF (FoundT) THEN
      IF (SIZE(Hwrk,1)*SIZE(Hwrk,2) /= n_ladder) CALL Fatal('GetFosterLadder', &
          '"' // key // '" does not have Homogenization Ladder Order entries')
      DO k = 1, n_ladder
        IF (SIZE(Hwrk,1) >= k) THEN
          taus(k) = Hwrk(k,1,1)
        ELSE
          taus(k) = Hwrk(1,k,1)
        END IF
      END DO
      DEALLOCATE(Hwrk)
    END IF

    IF (FoundR .AND. FoundT) RETURN

    IF (n_ladder /= 1) CALL Fatal('GetFosterLadder', &
        'Missing "' // TRIM(name) // ' Residues(N)" / "' // TRIM(name) // &
        ' Taus(N)"; the alpha/Sigma triplet is only accepted for order 1')

    ! Order 1 fallback: the original triplet.
    CALL GetTransientHomogenizationLadder(CompParams, name, 1, y0, alpha, SigmaMat)
    res(1)  = alpha
    taus(1) = SigmaMat(1,1)
!------------------------------------------------------------------------------
  END SUBROUTINE GetFosterLadder
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> BDF weights of a transient ladder state or coupling,
!>   x'(t^{n+1}) ~ ( a(1) x^{n+1} + a(2) x^n + a(3) x^{n-1} ) / dt,
!> for the given order (capped at 2), step dt and previous step dtp: the
!> weights of BDFLocal while the step is unchanged and those of VBDFLocal when
!> it changes, scaled by dt.
!------------------------------------------------------------------------------
  PURE FUNCTION LadderBDFWeights(Order, dt, dtp) RESULT(a)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER, INTENT(IN) :: Order
    REAL(KIND=dp), INTENT(IN) :: dt, dtp
    REAL(KIND=dp) :: a(3)
    REAL(KIND=dp) :: k

    IF (Order < 2) THEN
      a = [1._dp, -1._dp, 0._dp]
    ELSE IF (dtp <= 0._dp .OR. ABS(dtp - dt) <= ConstantStepTolerance * dt) THEN
      a = [1.5_dp, -2._dp, 0.5_dp]
    ELSE
      k = dt / dtp
      a = [(1._dp + 2._dp*k) / (1._dp + k), -(1._dp + k), k*k / (1._dp + k)]
    END IF
!------------------------------------------------------------------------------
  END FUNCTION LadderBDFWeights
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> BDF weights of this timestep for the transient homogenization ladders (the
!> reluctivity ladder of the AV solver, the foil sheet strand skin ladder) and
!> for the foil sheet strand coupling -(da/dt, t), which all take them from here
!> so that they integrate with one scheme. Order is the solver's BDF order. The
!> startup is that of the circuit coil couplings, first order on the first two
!> timesteps, and the previous step comes from the 'Timestep size' history, as
!> in Add1stOrderTime_CRS.
!------------------------------------------------------------------------------
  FUNCTION TransientLadderBDF(Order, dt) RESULT(a)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Order
    REAL(KIND=dp) :: dt, a(3)
    TYPE(Variable_t), POINTER :: DtVar
    REAL(KIND=dp) :: dtp

    IF (Order < 2 .OR. GetTimestep() <= 2) THEN
      a = LadderBDFWeights(1, dt, dt)
      RETURN
    END IF
    dtp = dt
    DtVar => VariableGet(CurrentModel % Mesh % Variables, 'Timestep size')
    IF (ASSOCIATED(DtVar)) THEN
      IF (ASSOCIATED(DtVar % PrevValues)) dtp = DtVar % PrevValues(1,1)
    END IF
    a = LadderBDFWeights(2, dt, dtp)
!------------------------------------------------------------------------------
  END FUNCTION TransientLadderBDF
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Foster coefficients of the foil sheet in-plane reluctivity, computed from the
!> physics instead of read from the SIF, so that harmonic and transient share one
!> source of truth.
!>
!>   mu_e(s)/mu0 = (1-ff) + ff [ sum_{n<=N} c_n/(1+s tau_n) + tail ],
!>   c_n = 2/((n-1/2)pi)^2,  tau_n = tau0/((n-1/2)pi)^2,  tail = 1 - sum c_n.
!>
!> The truncation remainder is folded into the constant so that mu_e is exact at
!> DC; the price is that the s -> infinity "fully excluded" limit becomes
!> approximate, which is outside the band of interest, exactly as for the tail
!> inductance of the strand skin ladder. nu_e = 1/mu_e is then rational of
!> degree N: its poles are the roots of the numerator of mu_e and its residues
!> follow analytically, r_k = T_k D(s_k)/(mu0 Nm'(s_k)).
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetNuFoster(tau0, ff, n_ladder, nu_inf, res, taus)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp), INTENT(IN)  :: tau0, ff
    INTEGER, INTENT(IN)        :: n_ladder
    REAL(KIND=dp), INTENT(OUT) :: nu_inf, res(n_ladder), taus(n_ladder)

    INTEGER, PARAMETER :: MAXN = MaxHomogLadderOrder
    REAL(KIND=dp) :: c(MAXN), tau(MAXN), den(0:MAXN), num(0:MAXN), prod(0:MAXN)
    REAL(KIND=dp) :: cmat(MAXN,MAXN), wr(MAXN), wi(MAXN), vdum(1,1), work(8*MAXN)
    REAL(KIND=dp) :: mu0, cst, sk, dval, dnum, leadD, leadN
    INTEGER :: n, k, i, j, info

    IF (n_ladder < 1 .OR. n_ladder > MAXN) &
        CALL Fatal('FoilSheetNuFoster', &
            'Foil sheet: "Homogenization Ladder Order" must be between 1 and '//I2S(MAXN)//'!')
    mu0 = 4.0d-7 * PI

    DO n = 1, n_ladder
      c(n)   = 2._dp / (((REAL(n,dp) - 0.5_dp)*PI)**2)
      tau(n) = tau0  / (((REAL(n,dp) - 0.5_dp)*PI)**2)
    END DO
    cst = (1._dp - ff) + ff * (1._dp - SUM(c(1:n_ladder)))

    ! den(s) = prod (1 + s tau_n), ascending coefficients.
    den = 0._dp; den(0) = 1._dp
    DO n = 1, n_ladder
      DO i = n, 1, -1
        den(i) = den(i) + tau(n)*den(i-1)
      END DO
    END DO

    ! num(s) = cst*den + ff * sum_n c_n * prod_{m/=n} (1 + s tau_m)
    num = cst * den
    DO n = 1, n_ladder
      prod = 0._dp; prod(0) = 1._dp
      j = 0
      DO i = 1, n_ladder
        IF (i == n) CYCLE
        j = j + 1
        DO k = j, 1, -1
          prod(k) = prod(k) + tau(i)*prod(k-1)
        END DO
      END DO
      num(0:n_ladder) = num(0:n_ladder) + ff*c(n)*prod(0:n_ladder)
    END DO

    leadD = den(n_ladder)
    leadN = num(n_ladder)
    IF (ABS(leadN) <= 0._dp) CALL Fatal('FoilSheetNuFoster', &
        'Foil sheet: degenerate reluctivity polynomial, lower "Homogenization Ladder Order"!')
    nu_inf = (leadD/leadN)/mu0

    ! Roots of num via the companion matrix of its monic form.
    cmat = 0._dp
    DO j = 1, n_ladder
      cmat(1,j) = -num(n_ladder-j)/leadN
    END DO
    DO i = 2, n_ladder
      cmat(i,i-1) = 1._dp
    END DO
    CALL DGEEV('N','N', n_ladder, cmat, MAXN, wr, wi, vdum, 1, vdum, 1, work, 8*MAXN, info)
    IF (info /= 0) CALL Fatal('FoilSheetNuFoster', &
        'Foil sheet: cannot factor the reluctivity polynomial, lower "Homogenization Ladder Order"!')

    DO k = 1, n_ladder
      IF (ABS(wi(k)) > 1.0d-8*MAX(ABS(wr(k)),1._dp)) &
          CALL Fatal('FoilSheetNuFoster', &
              'Foil sheet: complex pole in the reluctivity ladder, lower "Homogenization Ladder Order"!')
      sk = wr(k)
      IF (sk >= 0._dp) CALL Fatal('FoilSheetNuFoster', &
          'Foil sheet: unstable pole in the reluctivity ladder, lower "Homogenization Ladder Order"!')
      taus(k) = -1._dp/sk
      dval = 0._dp
      DO i = n_ladder, 0, -1
        dval = dval*sk + den(i)
      END DO
      dnum = 0._dp
      DO i = n_ladder, 1, -1
        dnum = dnum*sk + REAL(i,dp)*num(i)
      END DO
      res(k) = taus(k) * dval / (mu0 * dnum)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetNuFoster
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Dynamic part of the in-plane reluctivity of a 'layered' lamination stack,
!>   nu(s) - nu(0) = Kappa s - sum_k r_k s T_k / (1 + s T_k),
!> from the lamination modes of g = tanh(x)/x = sum_n c_n/(1 + s tau_n):
!>   mu(s) = mu0 [ (1-F) + F mu_r g(s) ],  c_n = 2/a_n^2,  tau_n = tau0/a_n^2,
!>   a_n = (n-1/2) pi,  tau0 = mu sigma d^2/4.
!> With LumpedTail the first N-1 modes are kept and all the others are lumped
!> into one pole that carries their DC weight and their first moment, so that the
!> DC value, the low-frequency eddy term nu'(0) = sigma d^2/(12F) (F mu_r/(1-F+F
!> mu_r))^2 (sigma d^2/12 at F = 1) and the s -> infinity limit (1-F) mu0 are
!> those of all modes; without it N modes and a constant DC tail.
!> The poles of nu are the zeros of mu(s): one between each pair of mode poles,
!> found by bisection, and one beyond the last while mu(infinity) > 0. When
!> mu(infinity) = 0 (F = 1 with LumpedTail) nu grows as Kappa s instead, and the
!> last slot (r = T = 0) is left for the state of that term. r_k = T_k/mu'(s_k)
!> is negative. A non-conducting stack (tau0 = 0) has no dynamic part.
!------------------------------------------------------------------------------
  SUBROUTINE LaminateNuFoster(tau0, Fill, mur, mu0, n_ladder, LumpedTail, Kappa, res, taus)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp), INTENT(IN)  :: tau0, Fill, mur, mu0
    INTEGER, INTENT(IN)        :: n_ladder
    LOGICAL, INTENT(IN)        :: LumpedTail
    REAL(KIND=dp), INTENT(OUT) :: Kappa, res(n_ladder), taus(n_ladder)

    ! geometric bisection halves log(b/a): 200 steps reach the double precision limit
    INTEGER, PARAMETER :: MaxBisections = 200
    REAL(KIND=dp) :: c(n_ladder), tau(n_ladder), cst, a, b, u, fu, dmu
    INTEGER :: nm, k, it, nroots

    Kappa = 0._dp
    res = 0._dp
    taus = 0._dp
    IF (n_ladder < 1 .OR. n_ladder > MaxHomogLadderOrder) CALL Fatal('LaminateNuFoster', &
        '"Laminate Ladder Order" must be between 1 and '//I2S(MaxHomogLadderOrder)//'!')
    IF (tau0 <= 0._dp) RETURN

    nm = n_ladder
    IF (LumpedTail) nm = n_ladder - 1
    DO k = 1, nm
      c(k) = 2._dp / (((REAL(k,dp) - 0.5_dp)*PI)**2)
      tau(k) = tau0 / (((REAL(k,dp) - 0.5_dp)*PI)**2)
    END DO
    IF (LumpedTail) THEN
      c(n_ladder) = 1._dp - SUM(c(1:nm))
      tau(n_ladder) = (tau0/3._dp - SUM(c(1:nm)*tau(1:nm))) / c(n_ladder)
      cst = 1._dp - Fill
    ELSE
      cst = (1._dp - Fill) + Fill * mur * (1._dp - SUM(c))
    END IF

    ! mu(s)/mu0 = cst + F mu_r sum c/(1 + s tau) rises monotonically in u = -s
    ! between its poles 1/tau_k (ascending), from -infinity to +infinity.
    nroots = n_ladder - 1
    IF (cst > 0._dp) nroots = n_ladder
    DO k = 1, nroots
      a = 1._dp / tau(k)
      IF (k < n_ladder) THEN
        b = 1._dp / tau(k+1)
      ELSE
        ! beyond the last pole mu/mu0 rises to cst; it is positive here
        b = 2._dp * (a + Fill * mur * SUM(c/tau) / cst)
      END IF
      DO it = 1, MaxBisections
        u = SQRT(a*b)
        IF (u <= a .OR. u >= b) EXIT
        fu = cst + Fill * mur * SUM(c / (1._dp - u*tau))
        IF (fu < 0._dp) THEN
          a = u
        ELSE
          b = u
        END IF
      END DO
      u = SQRT(a*b)
      taus(k) = 1._dp / u
      dmu = -mu0 * Fill * mur * SUM(c * tau / (1._dp - u*tau)**2)
      res(k) = taus(k) / dmu
    END DO
    IF (cst <= 0._dp) Kappa = 1._dp / (mu0 * Fill * mur * SUM(c/tau))
!------------------------------------------------------------------------------
  END SUBROUTINE LaminateNuFoster
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION FindSolverWithKey(key) RESULT (Solver)
!------------------------------------------------------------------------------
    IMPLICIT NONE

    CHARACTER(*) :: key

    LOGICAL :: Found
    INTEGER :: i
    TYPE(Solver_t), POINTER :: Solver

    ! Look for the solver we attach the circuit equations to:
    ! -------------------------------------------------------
    Found = .FALSE.
    DO i=1, CurrentModel % NumberOfSolvers
      Solver => CurrentModel % Solvers(i)
      IF(ListCheckPresent(Solver % Values, key)) THEN
        Found = .TRUE.
        EXIT
      END IF
    END DO

    IF (.NOT. Found) CALL Fatal('FindSolverWithKey', &
       TRIM(Key)//' keyword not found in any of the solvers!')

!------------------------------------------------------------------------------
  END FUNCTION FindSolverWithKey
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The solver that lists the given one in one of its slave solver slots.
!>
!> These are the slots DefUtils calls DefaultSlaveSolvers() with; a solver named
!> in one of them is run by the listing solver at that point of its cycle. Of
!> the six, only "Pre Solvers" (DefaultStart) and "Post Solvers" (DefaultFinish)
!> lie outside the host's nonlinear loop - the other four fire once per
!> nonlinear iteration - which is why they are the ones a circuit solver wants.
!>
!> Slot returns the name of the slot the solver was found in, blank if none.
!------------------------------------------------------------------------------
  FUNCTION FindSlaveSolverHost(SolverId,Slot) RESULT (Host)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: SolverId
    CHARACTER(LEN=*) :: Slot
    TYPE(Solver_t), POINTER :: Host

    CHARACTER(LEN=22), PARAMETER :: Slots(6) = [ CHARACTER(LEN=22) :: &
        'Pre Solvers', 'Post Solvers', 'Slave Solvers', &
        'Nonlinear Pre Solvers', 'Nonlinear Post Solvers', 'Assembly Solvers' ]
    INTEGER, POINTER :: Indexes(:)
    INTEGER :: i, j
    LOGICAL :: Found

    Host => NULL()
    Slot = ' '

    DO i=1,CurrentModel % NumberOfSolvers
      IF( i == SolverId ) CYCLE
      DO j=1,SIZE(Slots)
        Indexes => ListGetIntegerArray( CurrentModel % Solvers(i) % Values, &
            TRIM(Slots(j)), Found )
        IF(.NOT. Found ) CYCLE
        IF( ANY(Indexes == SolverId) ) THEN
          Host => CurrentModel % Solvers(i)
          Slot = TRIM(Slots(j))
          RETURN
        END IF
      END DO
    END DO
!------------------------------------------------------------------------------
  END FUNCTION FindSlaveSolverHost
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The host solver a circuit package solver belongs to, if it is declared.
!>
!> The pairing is written once, in whichever direction reads better:
!>
!>   Solver 2  ! the circuit solver
!>    Master Solver = Integer 3
!>
!>   Solver 3  ! the A solver
!>    Circuit Solver(2) = 2 6
!>
!> The two are exact inverses and either one suffices; given both, they have to
!> agree. Declared this way the pairing also wires the invocation, see
!> CircuitSolverBind().
!>
!> A solver named in one of the host's slave solver slots by hand is recognised
!> too, and Explicit comes back false for it: the invocation is already in place
!> and there is nothing left to wire.
!------------------------------------------------------------------------------
  FUNCTION FindCircuitHost(Solver,Explicit,Caller) RESULT (Host)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t) :: Solver
    LOGICAL :: Explicit
    CHARACTER(LEN=*) :: Caller
    TYPE(Solver_t), POINTER :: Host

    TYPE(Solver_t), POINTER :: Owner
    INTEGER, POINTER :: Indexes(:)
    CHARACTER(LEN=MAX_NAME_LEN) :: Slot
    INTEGER :: i, me
    LOGICAL :: Found

    Host => NULL()
    Explicit = .FALSE.
    me = Solver % SolverId

    ! Named from this end.
    i = ListGetInteger( Solver % Values,'Master Solver',Found )
    IF( Found ) THEN
      IF( i < 1 .OR. i > CurrentModel % NumberOfSolvers ) THEN
        CALL Fatal(Caller,'Invalid "Master Solver" index: '//I2S(i))
      END IF
      Host => CurrentModel % Solvers(i)
      Explicit = .TRUE.
    END IF

    ! Named from the other end.
    Owner => NULL()
    DO i=1,CurrentModel % NumberOfSolvers
      IF( i == me ) CYCLE
      Indexes => ListGetIntegerArray( CurrentModel % Solvers(i) % Values, &
          'Circuit Solver', Found )
      IF(.NOT. Found ) CYCLE
      IF(.NOT. ANY(Indexes == me) ) CYCLE
      Owner => CurrentModel % Solvers(i)
      EXIT
    END DO

    IF( ASSOCIATED(Owner) ) THEN
      IF( ASSOCIATED(Host) .AND. .NOT. ASSOCIATED(Host,Owner) ) THEN
        CALL Fatal(Caller,'"Master Solver" says '//I2S(Host % SolverId)//&
            ' but solver '//I2S(Owner % SolverId)//' claims this one in "Circuit Solver"')
      END IF
      Host => Owner
      Explicit = .TRUE.
    END IF

    IF( ASSOCIATED(Host) ) RETURN

    ! Written out as a slave solver slot by hand.
    Host => FindSlaveSolverHost(me,Slot)
!------------------------------------------------------------------------------
  END FUNCTION FindCircuitHost
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The FEM solver the circuit equations of the given circuit solver attach to.
!>
!> The declared host if there is one, see FindCircuitHost(). Failing that, the
!> first solver whose "Procedure" is one of the known magnetodynamics solvers -
!> which is how it has always worked and keeps every existing case file running,
!> but cannot tell two of them apart and does not see through a wrapper module.
!> Failing that, any solver carrying "Export Lagrange Multiplier", which is what
!> an A solver reached through a wrapper module still has.
!------------------------------------------------------------------------------
  FUNCTION FindCircuitASolver(Solver,Harmonic,Caller) RESULT (ASolver)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t) :: Solver
    LOGICAL :: Harmonic
    CHARACTER(LEN=*) :: Caller
    TYPE(Solver_t), POINTER :: ASolver

    CHARACTER(LEN=MAX_NAME_LEN) :: sname
    INTEGER :: i, j
    LOGICAL :: Found, Explicit

    ASolver => FindCircuitHost(Solver,Explicit,Caller)
    IF( ASSOCIATED(ASolver) ) THEN
      CALL Info(Caller,'Circuit equations attached to solver '//&
          I2S(ASolver % SolverId),Level=6)
      RETURN
    END IF

    ! The legacy match on the procedure name.
    DO i=1,CurrentModel % NumberOfSolvers
      sname = ListGetString( CurrentModel % Solvers(i) % Values,'Procedure',Found )
      IF(.NOT. Found ) CYCLE
      IF( Harmonic ) THEN
        j = INDEX( sname,'MagnetoDynamics2DHarmonic')
        IF(j==0) j = INDEX( sname,'WhitneyAVHarmonicSolver')
      ELSE
        j = INDEX( sname,'MagnetoDynamics2D')
        IF(j>0) THEN
          ! The harmonic solver's name contains the transient one's.
          IF( INDEX( sname,'MagnetoDynamics2DHarmonic') > 0 ) CYCLE
        END IF
        IF(j==0) j = INDEX( sname,'WhitneyAVSolver')
      END IF
      IF( j > 0 ) THEN
        ASolver => CurrentModel % Solvers(i)
        CALL Info(Caller,'Circuit equations attached to solver '//I2S(i)//&
            ' found by its "Procedure". Give "Master Solver" to be explicit.',Level=6)
        RETURN
      END IF
    END DO

    ! Last resort, before the caller would dereference a null pointer.
    ASolver => FindSolverWithKey('Export Lagrange Multiplier')
    CALL Info(Caller,'Circuit equations attached to solver '//&
        I2S(ASolver % SolverId)//', found by "Export Lagrange Multiplier"',Level=6)
!------------------------------------------------------------------------------
  END FUNCTION FindCircuitASolver
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The prefix the active circuit model's MATC symbols carry.
!>
!> Blank for the historical global namespace, so an existing definitions file
!> reads exactly as before.
!------------------------------------------------------------------------------
  FUNCTION CircuitMatcPrefix() RESULT (Prefix)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    CHARACTER(LEN=MAX_NAME_LEN) :: Prefix

    Prefix = ' '
    IF( ASSOCIATED(CurrentModel % CircuitModel) ) THEN
      IF( ALLOCATED(CurrentModel % CircuitModel % MatcPrefix) ) THEN
        Prefix = CurrentModel % CircuitModel % MatcPrefix
      END IF
    END IF
!------------------------------------------------------------------------------
  END FUNCTION CircuitMatcPrefix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The MATC symbol holding <Suffix> of circuit CId of the active circuit model.
!>
!> Every read of a circuit definition goes through here, so that two circuit
!> solvers can read two sets of definitions out of the one MATC namespace. The
!> result is fixed length rather than deferred: a deferred length character
!> function result shares a static hidden length under gfortran with OpenMP,
!> which is a trap not worth setting for the sake of a few trailing blanks.
!------------------------------------------------------------------------------
  FUNCTION CktSym(CId,Suffix) RESULT (Sym)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId
    CHARACTER(LEN=*) :: Suffix
    CHARACTER(LEN=MAX_NAME_LEN) :: Sym

    Sym = TRIM(CircuitMatcPrefix())//'C.'//i2s(CId)//'.'//Suffix
!------------------------------------------------------------------------------
  END FUNCTION CktSym
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Read the MATC namespace this circuit solver takes its definitions from.
!>
!> "Circuits" and "C.<p>.*" are plain MATC symbols in one flat, process wide
!> namespace, so two circuit solvers reading them unqualified would read the
!> same definitions. "Circuit Namespace = String ckt2" puts this solver's
!> symbols behind "ckt2.", i.e. it reads "ckt2.Circuits" and "ckt2.C.1.name.1",
!> and the definitions file is written to match:
!>
!>   $ ckt2.Circuits = 1
!>   $ ckt2.C.1.variables = 4
!>   $ ckt2.C.1.name.1 = "i_testsource"
!>
!> A separating dot is appended if the given name does not end in one, since a
!> namespace that ran straight into the symbol would be a trap. Unset means the
!> unqualified names, which is what every existing case file uses.
!------------------------------------------------------------------------------
  SUBROUTINE SetCircuitMatcPrefix(Ckt,Solver,Caller)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(CircuitModel_t), POINTER :: Ckt
    TYPE(Solver_t) :: Solver
    CHARACTER(LEN=*) :: Caller

    CHARACTER(:), ALLOCATABLE :: ns
    LOGICAL :: Found
    INTEGER :: n

    ns = ListGetString( Solver % Values,'Circuit Namespace',Found )
    IF(.NOT. Found ) THEN
      Ckt % MatcPrefix = ''
      RETURN
    END IF

    n = LEN_TRIM(ns)
    IF( n == 0 ) THEN
      Ckt % MatcPrefix = ''
      RETURN
    END IF

    IF( ns(n:n) == '.' ) THEN
      Ckt % MatcPrefix = ns(1:n)
    ELSE
      Ckt % MatcPrefix = ns(1:n)//'.'
    END IF

    CALL Info(Caller,'Reading circuit definitions from MATC namespace: '//&
        Ckt % MatcPrefix,Level=5)
!------------------------------------------------------------------------------
  END SUBROUTINE SetCircuitMatcPrefix
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Refuse two circuit models that would read the same Lagrange multiplier.
!>
!> The circuit variables live in the A solver's Lagrange multiplier vector, and
!> its name comes from the A solver: "Lagrange Multiplier Name", defaulting to
!> "Lagrange Multiplier <equation>". Two A solvers therefore already have two
!> vectors - unless they share an "Equation" name and neither names its
!> multiplier, in which case both circuit models would read and write one
!> vector, silently.
!------------------------------------------------------------------------------
  SUBROUTINE CheckCircuitMultiplierUnique(Ckt,Caller)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(CircuitModel_t), POINTER :: Ckt
    CHARACTER(LEN=*) :: Caller

    TYPE(CircuitModel_t), POINTER :: Other
    INTEGER :: i

    IF(.NOT. ALLOCATED(Ckt % MultName) ) RETURN
    IF(.NOT. ASSOCIATED(CurrentModel % CircuitModels) ) RETURN

    DO i=1,SIZE(CurrentModel % CircuitModels)
      Other => CurrentModel % CircuitModels(i)
      IF( Other % SolverId == 0 ) CYCLE
      IF( Other % SolverId == Ckt % SolverId ) CYCLE
      IF(.NOT. ALLOCATED(Other % MultName) ) CYCLE
      IF( Other % MultName /= Ckt % MultName ) CYCLE
      IF( ASSOCIATED(Other % ASolver, Ckt % ASolver) ) THEN
        CALL Fatal(Caller,'Solvers '//I2S(Other % SolverId)//' and '//&
            I2S(Ckt % SolverId)//' both put circuits on solver '//&
            I2S(Ckt % ASolver % SolverId))
      END IF
      CALL Fatal(Caller,'Circuit solvers '//I2S(Other % SolverId)//' and '//&
          I2S(Ckt % SolverId)//' share the Lagrange multiplier "'//&
          Ckt % MultName//'". Give the A solvers distinct "Lagrange Multiplier Name".')
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CheckCircuitMultiplierUnique
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Wire a circuit package solver into its host, and out of the solver list.
!>
!> Called from the circuit solvers' _init routines with the slot they belong in:
!> "Pre Solvers" for the ones that build the circuit equations, "Post Solvers"
!> for the one that reports on them. Those two are the slots DefUtils runs from
!> DefaultStart() and DefaultFinish(), i.e. the only two of the six that lie
!> outside the host's nonlinear loop - which is where circuits run today, so
!> nothing about the numerics changes, only where the call comes from.
!>
!> A declared pairing ("Master Solver" or the host's "Circuit Solver") is taken
!> to mean the host runs the solver, so the slot is filled in here rather than
!> written out a second time by hand. Either keyword on its own is enough.
!>
!> The solver is then taken out of the solver list, or it would run twice, once
!> from the main loop and once from its host. The exec flag is set directly and
!> not only through the keyword, since AddSolvers() has already read
!> "Exec Solver" into it by the time any _init runs.
!>
!> An explicit "Exec Solver" turns all of this off and leaves only the
!> association: saying where a solver runs is the user's call. So is writing the
!> slot out by hand, which still works and needs nothing added.
!------------------------------------------------------------------------------
  SUBROUTINE CircuitSolverBind(Solver,Slot,Caller)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Solver_t) :: Solver
    CHARACTER(LEN=*) :: Slot
    CHARACTER(LEN=*) :: Caller

    TYPE(Solver_t), POINTER :: Host
    INTEGER, POINTER :: Indexes(:)
    INTEGER, ALLOCATABLE :: NewIndexes(:)
    CHARACTER(LEN=MAX_NAME_LEN) :: OldSlot
    LOGICAL :: Explicit, Found

    IF( ListCheckPresent( Solver % Values,'Exec Solver') ) RETURN

    Host => FindCircuitHost(Solver,Explicit,Caller)
    IF(.NOT. ASSOCIATED(Host) ) RETURN

    IF( Explicit ) THEN
      ! Only if some slot does not already name it, so that a hand written slot
      ! is not duplicated by the one we would add.
      IF(.NOT. ASSOCIATED(FindSlaveSolverHost(Solver % SolverId,OldSlot)) ) THEN
        Indexes => ListGetIntegerArray( Host % Values, Slot, Found )
        IF( Found ) THEN
          ALLOCATE(NewIndexes(SIZE(Indexes)+1))
          NewIndexes(1:SIZE(Indexes)) = Indexes
          NewIndexes(SIZE(Indexes)+1) = Solver % SolverId
        ELSE
          ALLOCATE(NewIndexes(1))
          NewIndexes(1) = Solver % SolverId
        END IF
        CALL ListAddIntegerArray( Host % Values, Slot, SIZE(NewIndexes), NewIndexes )
        CALL Info(Caller,'Added to the "'//TRIM(Slot)//'" slot of solver '//&
            I2S(Host % SolverId),Level=5)
      END IF
    END IF

    CALL Info(Caller,'Solver is run by solver '//I2S(Host % SolverId)//&
        ', taking it out of the solver list',Level=5)
    CALL ListAddString( Solver % Values,'Exec Solver','never')
    Solver % SolverExecWhen = SOLVER_EXEC_NEVER
!------------------------------------------------------------------------------
  END SUBROUTINE CircuitSolverBind
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------





  
!------------------------------------------------------------------------------
!> Values of a direction field ('Alpha' or 'Beta') at the nodes of an element.
!> Direction Method = distance leaves an elemental copy ('Alpha Direction') that
!> holds each body's own value at the nodes touching windings share, and that is
!> read. The copy of the Laplace method comes from a solve per body and differs
!> from the nodal field in the last digits, so there the nodal field is read, as
!> before.
!------------------------------------------------------------------------------
  SUBROUTINE GetDirectionLocalField(x, FieldName, Element)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: x(:)
    CHARACTER(LEN=*) :: FieldName
    TYPE(Element_t), POINTER :: Element
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: Found

    Var => VariableGet(CurrentModel % Mesh % Variables, FieldName)
    IF (ASSOCIATED(Var)) THEN
      IF (ASSOCIATED(Var % Solver)) THEN
        IF (ListGetString(Var % Solver % Values, 'Direction Method', Found) == 'distance') THEN
          CALL GetLocalSolution(x, FieldName//' Direction', UElement=Element, Found=Found)
          IF (Found) RETURN
        END IF
      END IF
    END IF
    CALL GetLocalSolution(x, FieldName, UElement=Element)
!------------------------------------------------------------------------------
  END SUBROUTINE GetDirectionLocalField
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Nodal values of the stacking coordinate and the across coordinate of a
!> flat wire or foil sheet element, taken from the Alpha and Beta direction
!> fields (GetDirectionLocalField) and mapped onto 0..1 over the element's
!> component. Windings that touch are numbered as a chain, winding k spanning
!> k-1..k, so the component's own ends, published by SetSheetFieldRanges, are
!> subtracted here; for a winding spanning 0..1 the map is the identity.
!------------------------------------------------------------------------------
  SUBROUTINE GetFlatWireLocalFields(StackAlongAlpha, Element, n, sStack, sAcross)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    LOGICAL :: StackAlongAlpha
    TYPE(Element_t), POINTER :: Element
    INTEGER :: n
    REAL(KIND=dp) :: sStack(:), sAcross(:)
    REAL(KIND=dp) :: alpha(n), beta(n)
    TYPE(ValueList_t), POINTER :: CompParams
    REAL(KIND=dp), POINTER :: Rng(:)
    LOGICAL :: Found

    CALL GetDirectionLocalField(alpha, 'Alpha', Element)
    CALL GetDirectionLocalField(beta, 'Beta', Element)
    CompParams => GetComponentParams(Element)
    IF (ASSOCIATED(CompParams)) THEN
      Rng => ListGetConstRealArray1(CompParams, 'Foil Sheet Alpha Range', Found)
      IF (Found) alpha = (alpha - Rng(1)) / (Rng(2) - Rng(1))
      Rng => ListGetConstRealArray1(CompParams, 'Foil Sheet Beta Range', Found)
      IF (Found) beta = (beta - Rng(1)) / (Rng(2) - Rng(1))
    END IF
    IF (StackAlongAlpha) THEN
      sStack(1:n) = alpha
      sAcross(1:n) = beta
    ELSE
      sStack(1:n) = beta
      sAcross(1:n) = alpha
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE GetFlatWireLocalFields
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> 1-based turn cell index of a point with normalized coordinates sStack and
!> sAcross in [0,1]. Cells are numbered across first, then along the stack.
!------------------------------------------------------------------------------
  FUNCTION FlatWireCellIndex(nStack, nAcross, sStack, sAcross) RESULT(k)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nStack, nAcross, k
    REAL(KIND=dp) :: sStack, sAcross
    INTEGER :: ks, ka

    ks = MIN(nStack,  MAX(1, FLOOR(sStack  * nStack)  + 1))
    ka = MIN(nAcross, MAX(1, FLOOR(sAcross * nAcross) + 1))
    k = (ks-1) * nAcross + ka
!------------------------------------------------------------------------------
  END FUNCTION FlatWireCellIndex
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Foil sheet: 1-based cell index (along the stacking direction) and segment
!> index (across it) of a point with normalized coordinates in [0,1].
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetStrand(nCells, nSegments, sStack, sAcross, k, j)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSegments, k, j
    REAL(KIND=dp) :: sStack, sAcross

    k = MIN(nCells,    MAX(1, FLOOR(sStack  * nCells)    + 1))
    j = MIN(nSegments, MAX(1, FLOOR(sAcross * nSegments) + 1))
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetStrand
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Local reluctivity tensor directions of a foil sheet. Local direction 1 is
!> Alpha, 2 is Beta and 3 is Gamma, the current direction, which lies in the
!> turn plane whichever way the turns are stacked. The stacking normal keeps
!> 1/mu0 and the two in-plane directions carry the complex stack permeability,
!> so 'Stacking Direction' alone decides which tensor component is which:
!> alpha stacking (foils, flatwise flat wire) homogenizes Beta and Gamma,
!> beta stacking (edgewise flat wire) homogenizes Alpha and Gamma.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetNuDirections(StackAlongAlpha, dStack, dPlane)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    LOGICAL :: StackAlongAlpha
    INTEGER :: dStack, dPlane(2)

    IF (StackAlongAlpha) THEN
      dStack = 1
      dPlane = [2, 3]
    ELSE
      dStack = 2
      dPlane = [1, 3]
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetNuDirections
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Reluctivity keyword of a local direction of a homogenized block: 'Nu 11',
!> 'Nu 22' or 'Nu 33'.
!------------------------------------------------------------------------------
  FUNCTION HomogNuKey(d) RESULT(key)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: d
    CHARACTER(LEN=5) :: key

    WRITE(key,'(A,I1,I1)') 'Nu ', d, d
!------------------------------------------------------------------------------
  END FUNCTION HomogNuKey
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Reluctivity keyword of a local direction of a foil sheet.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetNuKey(d) RESULT(key)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: d
    CHARACTER(LEN=5) :: key

    key = HomogNuKey(d)
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetNuKey
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Elemental reluctivity ladder state of a foil sheet along local direction d,
!> declared by WhitneyAVSolver_Init. It is not 'Xi Alpha' / 'Xi Beta', which a
!> homogenized stranded winding in the same model declares in its SIF with its
!> own ladder order.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetXiName(d) RESULT(vname)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: d
    CHARACTER(LEN=:), ALLOCATABLE :: vname

    vname = 'Foil Sheet Xi '//TRIM(HomogDirName(d))
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetXiName
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Elemental reluctivity ladder state of a homogenized stranded winding along
!> local direction d, which its SIF declares as an -elem Exported Variable with
!> 'Homogenization Ladder Order' dofs.
!------------------------------------------------------------------------------
  FUNCTION StrandedXiName(d) RESULT(vname)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: d
    CHARACTER(LEN=:), ALLOCATABLE :: vname

    vname = 'Xi '//TRIM(HomogDirName(d))
!------------------------------------------------------------------------------
  END FUNCTION StrandedXiName
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Offset of the strand (l,j) current dof inside the foil sheet voltage
!> variable, l being the sub-layer index along the stack. Layout: 0 = V,
!> 1..nCells = V_k, then the strands sub-layer by sub-layer. With one sub-layer
!> per turn the sub-layer index is the cell index and this is the old layout.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetStrandDof(nCells, nSegments, l, j) RESULT(ind)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSegments, l, j, ind

    ind = nCells + (l-1) * nSegments + j
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetStrandDof
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Stacking coordinate edges of strand band l of a foil sheet. With one band per
!> turn the band fills the pitch and the current is smeared over it, which is
!> the validated model. With nSublayers > 1 the bands are the copper itself: the
!> m of them sit in the central 'Fill Factor' of the pitch, t/m apart, and the
!> two margins of (1-ff)/2 carry no strand. That spacing is the whole point -
!> the loop area between two sub-layers of a turn is what drives the intra-turn
!> circulating current, and over the pitch it would be 1/ff too large.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetBand(nCells, nSublayers, ff, l, s1, s2)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSublayers, l
    REAL(KIND=dp) :: ff, s1, s2
    INTEGER :: k, ls
    REAL(KIND=dp) :: pitch

    pitch = 1._dp / nCells
    IF (nSublayers == 1) THEN
      s1 = (l-1) * pitch
      s2 = l * pitch
    ELSE
      k  = (l-1) / nSublayers + 1
      ls = l - (k-1) * nSublayers
      s1 = (k-1) * pitch + 0.5_dp * (1._dp - ff) * pitch + (ls-1) * ff * pitch / nSublayers
      s2 = s1 + ff * pitch / nSublayers
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetBand
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Strand band of a stacking coordinate, 0 when the point is in the insulation
!> margin of its turn and carries no strand.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetBandIndex(nCells, nSublayers, ff, s) RESULT(l)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSublayers, l
    REAL(KIND=dp) :: ff, s
    INTEGER :: k, ls
    REAL(KIND=dp) :: u, marg

    k = MIN(nCells, MAX(1, FLOOR(s * nCells) + 1))
    IF (nSublayers == 1) THEN
      l = k
      RETURN
    END IF
    u = s * nCells - (k-1)
    marg = 0.5_dp * (1._dp - ff)
    IF (u < marg .OR. u > 1._dp - marg) THEN
      l = 0
      RETURN
    END IF
    ls = MIN(nSublayers, MAX(1, FLOOR((u - marg) * nSublayers / ff) + 1))
    l = (k-1) * nSublayers + ls
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetBandIndex
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Strand bands l1..l2 that an element spanning stacking coordinates
!> [smin, smax] can touch, with one band of margin on each side for higher
!> order elements. Uses the band edges of FoilSheetBand, so sub-layers packed
!> into the copper fraction of the pitch are preallocated where they are
!> assembled; with one band per turn this is the uniform range of before.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetBandRange(nCells, nSublayers, ff, smin, smax, l1, l2)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSublayers, l1, l2
    REAL(KIND=dp) :: ff, smin, smax
    INTEGER :: nLayers, k, l
    REAL(KIND=dp) :: s1, s2

    nLayers = nCells * nSublayers
    IF (nSublayers == 1) THEN
      l1 = MAX(1, FLOOR(smin * nLayers))
      l2 = MIN(nLayers, FLOOR(smax * nLayers) + 2)
      RETURN
    END IF

    ! First band ending at or above smin, searched in the turn holding smin;
    ! none there means smin is in the upper margin, so the next turn starts it.
    k = MIN(nCells, MAX(1, FLOOR(smin * nCells) + 1))
    l1 = k * nSublayers + 1
    DO l = (k-1) * nSublayers + 1, k * nSublayers
      CALL FoilSheetBand(nCells, nSublayers, ff, l, s1, s2)
      IF (s2 >= smin) THEN
        l1 = l
        EXIT
      END IF
    END DO

    ! Last band starting at or below smax; none in its turn means smax is in
    ! the lower margin, so the previous turn ends it.
    k = MIN(nCells, MAX(1, FLOOR(smax * nCells) + 1))
    l2 = (k-1) * nSublayers
    DO l = k * nSublayers, (k-1) * nSublayers + 1, -1
      CALL FoilSheetBand(nCells, nSublayers, ff, l, s1, s2)
      IF (s1 <= smax) THEN
        l2 = l
        EXIT
      END IF
    END DO

    l1 = MIN(nLayers, MAX(1, l1 - 1))
    l2 = MAX(1, MIN(nLayers, l2 + 1))
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetBandRange
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Turn cell of a sub-layer: sub-layers (k-1)*nSublayers+1 .. k*nSublayers are
!> the same conductor in parallel and share the voltage dof of turn cell k.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetLayerCell(nSublayers, l) RESULT(k)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nSublayers, l, k

    k = (l-1) / nSublayers + 1
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetLayerCell
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Euler potential form of the foil sheet strand direction at an integration
!> point: t = s * grad(stack) x grad(across), with s = +-1 fixed once per
!> component so that t points along grad(W). Swapping the two fields only flips
!> the cross product, which the sign absorbs, so the strand direction is the
!> same physical field for either stacking direction.
!>
!> This field is exactly solenoidal in the discrete weak sense - it is a cross
!> product of two gradients, so div t vanishes identically and its normal
!> component is continuous across element faces, because it only involves the
!> tangential gradients of the two continuous nodal fields. It is also exactly
!> tangential to every iso-surface of Alpha and of Beta, which are precisely the
!> strand interfaces, so a strand-wise constant current density c_kj * t carries
!> no current across them: div(c t) = grad(c) . t = 0 because grad(c) is a
!> combination of grad(Alpha) and grad(Beta), both perpendicular to t. That is
!> what makes the piecewise constant strand source consistent, provided the
!> strand index is taken at the integration point (FoilSheetStrand on the
!> interpolated Alpha and Beta), not once per element.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetDirection(sStack, sAcross, dBasisdx, n, sgn) RESULT(t)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: sStack(:), sAcross(:), dBasisdx(:,:), sgn, t(3)
    INTEGER :: n
    REAL(KIND=dp) :: ga(3), gb(3)

    ga = MATMUL(sStack(1:n), dBasisdx(1:n,:))
    gb = MATMUL(sAcross(1:n), dBasisdx(1:n,:))
    t(1) = ga(2)*gb(3) - ga(3)*gb(2)
    t(2) = ga(3)*gb(1) - ga(1)*gb(3)
    t(3) = ga(1)*gb(2) - ga(2)*gb(1)
    t = sgn * t
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetDirection
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Sum a per-strand array over the partitions in one call, over the same ranks
!> as ParallelReduction. Every partition must pass the same length.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetSumOverPartitions(a)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: a(:)
    REAL(KIND=dp), ALLOCATABLE :: s(:)
    INTEGER :: comm, ierr, i

    IF (ParEnv % PEs <= 1 .OR. SIZE(a) == 0) RETURN
    IF (.NOT. ASSOCIATED(ParEnv % Active)) THEN
      DO i = 1, SIZE(a)
        a(i) = ParallelReduction(a(i))
      END DO
      RETURN
    END IF
    comm = ParEnv % ActiveComm
    IF (COUNT(ParEnv % Active) <= 0) comm = ELMER_COMM_WORLD
    ALLOCATE(s(SIZE(a)))
    CALL MPI_ALLREDUCE(a, s, SIZE(a), MPI_DOUBLE_PRECISION, MPI_SUM, comm, ierr)
    a = s
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetSumOverPartitions
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> A foil sheet strand with no integration point of its own would leave a zero
!> row in the circuit matrix. Fail early and say which (cell, segment) is empty.
!------------------------------------------------------------------------------
  SUBROUTINE CheckFoilSheetStrands(Comp)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    REAL(KIND=dp) :: w, wmax, bs1, bs2, bandflux
    INTEGER :: k, j, ind, nempty, nLayers, nw

    ! The array is summed over the partitions, so its length has to be the same
    ! on every partition. Reduce the length first and make the array match it,
    ! rather than returning early where the state happens to be missing.
    nw = 0
    IF (ALLOCATED(Comp % StrandWeight)) nw = SIZE(Comp % StrandWeight)
    nw = ParallelReduction(nw, 2)
    IF (nw <= 0) RETURN
    IF (.NOT. ALLOCATED(Comp % StrandWeight)) THEN
      ALLOCATE(Comp % StrandWeight(nw))
      Comp % StrandWeight = 0._dp
    END IF

    CALL FoilSheetSumOverPartitions(Comp % StrandWeight)
    wmax = MAXVAL(Comp % StrandWeight)
    IF (wmax <= 0._dp) RETURN

    nempty = 0
    nLayers = Comp % nCells * Comp % nSublayers
    DO k = 1, nLayers
      DO j = 1, Comp % nSegments
        ind = (k-1) * Comp % nSegments + j
        w = Comp % StrandWeight(ind)
        IF (w > 1.0d-8 * wmax) CYCLE
        nempty = nempty + 1
        IF (nempty <= 20) CALL Error('CheckFoilSheetStrands', &
            'Foil sheet strand (sub-layer '//I2S(k)//', segment '//I2S(j)//') has no element!')
      END DO
    END DO

    IF (nempty > 0) THEN
      CALL Error('CheckFoilSheetStrands','Component '//I2S(Comp % ComponentId)//': '// &
          I2S(nempty)//' of '//I2S(nLayers * Comp % nSegments)//' strands are empty.')
      CALL Fatal('CheckFoilSheetStrands', &
          'Lower "Sheet Cells" / "Sheet Segments" / "Sheet Sublayers" or refine the coil mesh!')
    END IF

    ! With the Euler potential direction the strand flux is exactly
    ! Delta(alpha_k)*Delta(beta_j) = 1/(nCells*nSegments), so this ratio is 1 up
    ! to the quadrature error of the elements cut by a strand interface. It is
    ! the sharpest check that the strand bookkeeping and the direction sign are
    ! right, and it is mesh independent.
    ! The flux of a band is its own stacking width times its segment width, so
    ! this ratio is 1 up to quadrature error whatever the layout. With copper
    ! only bands the width carries the fill factor, which is why it is taken
    ! from FoilSheetBand rather than assumed uniform.
    CALL FoilSheetBand(Comp % nCells, Comp % nSublayers, Comp % FillFactor, 1, bs1, bs2)
    bandflux = (bs2 - bs1) / Comp % nSegments
    WRITE(Message,'(A,F14.10,A,F14.10)') 'Foil sheet strand flux / (dStack dAcross): min ', &
        MINVAL(Comp % StrandWeight) / bandflux, &
        '  max ', MAXVAL(Comp % StrandWeight) / bandflux
    CALL Info('CheckFoilSheetStrands', Message, Level=5)
!------------------------------------------------------------------------------
  END SUBROUTINE CheckFoilSheetStrands
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> tanh(u)/u for complex u, the one transcendental the foil sheet homogenization
!> needs: the sheet conductivity is ff*sigma*tanh(u)/u and the in-plane
!> permeability is mu0[(1-ff) + ff tanh(u)/u], with u = (1+i) t/(2 delta).
!> The series keeps it accurate as u -> 0, where tanh(u)/u is 0/0.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetTanhOverU(u) RESULT(v)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    COMPLEX(KIND=dp) :: u, v

    IF (ABS(u) < 1.0d-4) THEN
      v = 1._dp - u*u/3._dp
    ELSE
      v = TANH(u)/u
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetTanhOverU
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Volume of a sub tetrahedron relative to its parent. The sub tet is given by
!> the barycentric coordinates of its four vertices in the parent, t(bary,vertex),
!> so the parent itself has the identity and volume 1.
!------------------------------------------------------------------------------
  FUNCTION TetVolumeFraction(t) RESULT(vol)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: t(4,4), vol
    REAL(KIND=dp) :: d1(3), d2(3), d3(3)

    d1 = t(2:4,2) - t(2:4,1)
    d2 = t(2:4,3) - t(2:4,1)
    d3 = t(2:4,4) - t(2:4,1)
    vol = ABS( d1(1)*(d2(2)*d3(3) - d2(3)*d3(2)) &
             - d1(2)*(d2(1)*d3(3) - d2(3)*d3(1)) &
             + d1(3)*(d2(1)*d3(2) - d2(2)*d3(1)) )
!------------------------------------------------------------------------------
  END FUNCTION TetVolumeFraction
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Clip a list of sub tetrahedra of a common parent by the half space f >= 0,
!> where f is affine on the parent and given by its four nodal values fNod.
!> A tet cut by a plane leaves a tet (one vertex inside), a wedge (three inside)
!> or a wedge (two inside); a wedge splits into three tets, so the result is
!> again a list of tets and the recursion over several planes stays closed.
!> Vertices are carried as barycentric coordinates of the parent, which keeps
!> the cut exact and lets every integrand be evaluated from the parent basis.
!> A plane through a vertex or an edge produces zero volume pieces, which are
!> kept here and dropped by the caller on their volume.
!------------------------------------------------------------------------------
  SUBROUTINE ClipTetsByHalfSpace(tets, ntet, fNod, MaxTet)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: ntet, MaxTet
    REAL(KIND=dp) :: tets(4,4,MaxTet), fNod(4)

    REAL(KIND=dp) :: out(4,4,MaxTet), fv(4), tt, a(4,3), b(4,3)
    INTEGER :: i, v, nout, nin, ins(4), outs(4), nio, noo, p, q, r, s

    nout = 0
    DO i = 1, ntet
      DO v = 1, 4
        fv(v) = SUM( tets(1:4,v,i) * fNod(1:4) )
      END DO

      nio = 0; noo = 0
      DO v = 1, 4
        IF (fv(v) >= 0._dp) THEN
          nio = nio + 1; ins(nio) = v
        ELSE
          noo = noo + 1; outs(noo) = v
        END IF
      END DO
      nin = nio

      SELECT CASE(nin)

      CASE(0)
        CYCLE

      CASE(4)
        nout = nout + 1
        IF (nout > MaxTet) CALL Fatal('ClipTetsByHalfSpace','Too many pieces!')
        out(:,:,nout) = tets(:,:,i)

      CASE(1)
        ! One vertex inside: a single corner tet.
        p = ins(1)
        nout = nout + 1
        IF (nout > MaxTet) CALL Fatal('ClipTetsByHalfSpace','Too many pieces!')
        out(:,1,nout) = tets(:,p,i)
        DO v = 1, 3
          q = outs(v)
          tt = fv(p) / (fv(p) - fv(q))
          out(:,v+1,nout) = (1._dp - tt) * tets(:,p,i) + tt * tets(:,q,i)
        END DO

      CASE(3)
        ! Three vertices inside: the tet minus the corner at the outside vertex,
        ! i.e. a wedge between the inside triangle and its cut image.
        s = outs(1)
        DO v = 1, 3
          p = ins(v)
          a(:,v) = tets(:,p,i)
          tt = fv(p) / (fv(p) - fv(s))
          b(:,v) = (1._dp - tt) * tets(:,p,i) + tt * tets(:,s,i)
        END DO
        CALL EmitWedge(out, nout, MaxTet, a, b)

      CASE(2)
        ! Two vertices inside: a wedge whose triangular ends sit at the two
        ! inside vertices.
        p = ins(1); q = ins(2)
        r = outs(1); s = outs(2)
        a(:,1) = tets(:,p,i)
        tt = fv(p) / (fv(p) - fv(r))
        a(:,2) = (1._dp - tt) * tets(:,p,i) + tt * tets(:,r,i)
        tt = fv(p) / (fv(p) - fv(s))
        a(:,3) = (1._dp - tt) * tets(:,p,i) + tt * tets(:,s,i)
        b(:,1) = tets(:,q,i)
        tt = fv(q) / (fv(q) - fv(r))
        b(:,2) = (1._dp - tt) * tets(:,q,i) + tt * tets(:,r,i)
        tt = fv(q) / (fv(q) - fv(s))
        b(:,3) = (1._dp - tt) * tets(:,q,i) + tt * tets(:,s,i)
        CALL EmitWedge(out, nout, MaxTet, a, b)

      END SELECT
    END DO

    ntet = nout
    IF (nout > 0) tets(:,:,1:nout) = out(:,:,1:nout)
!------------------------------------------------------------------------------
  END SUBROUTINE ClipTetsByHalfSpace
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Split a triangular wedge with ends a(:,1:3) and b(:,1:3), vertex v of one end
!> matching vertex v of the other, into three tetrahedra.
!------------------------------------------------------------------------------
  SUBROUTINE EmitWedge(out, nout, MaxTet, a, b)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nout, MaxTet
    REAL(KIND=dp) :: out(4,4,MaxTet), a(4,3), b(4,3)

    IF (nout + 3 > MaxTet) CALL Fatal('EmitWedge','Too many pieces!')

    nout = nout + 1
    out(:,1,nout) = a(:,1); out(:,2,nout) = a(:,2)
    out(:,3,nout) = a(:,3); out(:,4,nout) = b(:,3)

    nout = nout + 1
    out(:,1,nout) = a(:,1); out(:,2,nout) = a(:,2)
    out(:,3,nout) = b(:,3); out(:,4,nout) = b(:,2)

    nout = nout + 1
    out(:,1,nout) = a(:,1); out(:,2,nout) = b(:,2)
    out(:,3,nout) = b(:,3); out(:,4,nout) = b(:,1)
!------------------------------------------------------------------------------
  END SUBROUTINE EmitWedge
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Exact decomposition of a linear tetrahedron into its foil sheet strand
!> pieces. The stacking and across fields are linear inside the tet, so the part
!> of the tet that belongs to strand (k,j) is the convex polytope cut out by
!>    a_k <= stack <= a_(k+1),  b_j <= across <= b_(j+1),
!> obtained here by clipping against the at most four planes that cross the
!> element. One piece is returned per strand: its volume fraction of the parent
!> and the barycentric coordinates of its centroid. Every strand integrand of
!> the foil sheet kernel is affine on the parent tet - t is constant, the nodal
!> gradients are constant, the Whitney edge basis is linear - so the value at
!> the centroid times the volume integrates it exactly, and no quadrature error
!> is left in the strand volume fractions.
!>
!> The outermost cells are open ended on purpose, matching the clamping in
!> FoilSheetStrand, so nodes that fall slightly outside [0,1] still belong to
!> the first or last strand instead of being dropped.
!>
!> With copper only bands the strand pieces cover the fill factor of the
!> element, not all of it. WithGaps additionally emits the two insulation
!> margins of every turn as pieces of strand 0, so that the pieces tile the
!> element and integrate the block quantities (the magnetic energy, the
!> homogenization loss) as exactly as they integrate the strand ones. The post
!> processing needs that; the circuit kernels only look at the strands.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetPieces(nCells, nSegments, aNod, bNod, nPiece, pCell, pSeg, pVol, pBary, &
      nSublayers, ff, WithGaps)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSegments, nPiece, pCell(:), pSeg(:)
    REAL(KIND=dp) :: aNod(4), bNod(4), pVol(:), pBary(:,:)
    INTEGER, OPTIONAL :: nSublayers
    REAL(KIND=dp), OPTIONAL :: ff
    LOGICAL, OPTIONAL :: WithGaps

    INTEGER, PARAMETER :: MaxTet = 96
    REAL(KIND=dp) :: tets(4,4,MaxTet), da, db, vol, vtot, ctot(4), plane(4)
    REAL(KIND=dp) :: fillf, s1, s2, marg
    INTEGER :: k, j, l, ls, msub, kmin, kmax, jmin, jmax, i, v, ntet, g
    LOGICAL :: Gaps

    msub = 1
    IF (PRESENT(nSublayers)) msub = nSublayers
    fillf = 1._dp
    IF (PRESENT(ff)) fillf = ff
    Gaps = .FALSE.
    IF (PRESENT(WithGaps)) Gaps = WithGaps

    da = 1._dp / nCells
    db = 1._dp / nSegments

    CALL FoilSheetStrand(nCells, nSegments, MINVAL(aNod), MINVAL(bNod), kmin, jmin)
    CALL FoilSheetStrand(nCells, nSegments, MAXVAL(aNod), MAXVAL(bNod), kmax, jmax)

    nPiece = 0
    IF (msub > 1) THEN
      ! Copper only bands. Both band faces are hard planes - the insulation
      ! margins of a turn belong to no strand and are simply not emitted, so
      ! the pieces cover the fill factor of the element, not all of it.
      DO k = kmin, kmax
        DO ls = 1, msub
          l = (k-1) * msub + ls
          CALL FoilSheetBand(nCells, msub, fillf, l, s1, s2)
          DO j = jmin, jmax

            ntet = 1
            tets(:,:,1) = 0._dp
            DO v = 1, 4
              tets(v,v,1) = 1._dp
            END DO

            plane = aNod - s1
            CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
            IF (ntet > 0) THEN
              plane = s2 - aNod
              CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
            END IF
            IF (ntet > 0 .AND. j > 1) THEN
              plane = bNod - REAL(j-1,dp) * db
              CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
            END IF
            IF (ntet > 0 .AND. j < nSegments) THEN
              plane = REAL(j,dp) * db - bNod
              CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
            END IF
            IF (ntet <= 0) CYCLE

            vtot = 0._dp
            ctot = 0._dp
            DO i = 1, ntet
              vol = TetVolumeFraction(tets(:,:,i))
              IF (vol <= 0._dp) CYCLE
              vtot = vtot + vol
              DO v = 1, 4
                ctot = ctot + 0.25_dp * vol * tets(:,v,i)
              END DO
            END DO
            IF (vtot <= 1.0d-14) CYCLE

            IF (nPiece >= SIZE(pCell)) THEN
              WRITE(Message,'(A,I0,A,I0,A,I0,A,I0,A)') 'An element straddles more than ', &
                  SIZE(pCell), ' strands of the ', nCells, ' x ', msub, ' x ', nSegments, ' layout'
              CALL Error('FoilSheetPieces', Message)
              CALL Fatal('FoilSheetPieces', &
                  'Lower "Sheet Sublayers" / "Sheet Segments" or refine the coil mesh!')
            END IF
            nPiece = nPiece + 1
            pCell(nPiece) = l
            pSeg(nPiece)  = j
            pVol(nPiece)  = vtot
            pBary(:,nPiece) = ctot / vtot
          END DO
        END DO
      END DO

      marg = 0.5_dp * (1._dp - fillf) * da
      IF (.NOT. Gaps .OR. marg <= 0._dp) RETURN

      ! The insulation margins, g = 1 below the copper of turn k and g = 2
      ! above it. The margin of the first turn is open below and that of the
      ! last one open above, as the band index is for a point outside [0,1].
      DO k = kmin, kmax
        DO g = 1, 2
          IF (g == 1) THEN
            s1 = REAL(k-1,dp) * da; s2 = s1 + marg
          ELSE
            s2 = REAL(k,dp) * da;   s1 = s2 - marg
          END IF

          ntet = 1
          tets(:,:,1) = 0._dp
          DO v = 1, 4
            tets(v,v,1) = 1._dp
          END DO

          IF (.NOT. (g == 1 .AND. k == 1)) THEN
            plane = aNod - s1
            CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
          END IF
          IF (ntet > 0 .AND. .NOT. (g == 2 .AND. k == nCells)) THEN
            plane = s2 - aNod
            CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
          END IF
          IF (ntet <= 0) CYCLE

          vtot = 0._dp
          ctot = 0._dp
          DO i = 1, ntet
            vol = TetVolumeFraction(tets(:,:,i))
            IF (vol <= 0._dp) CYCLE
            vtot = vtot + vol
            DO v = 1, 4
              ctot = ctot + 0.25_dp * vol * tets(:,v,i)
            END DO
          END DO
          IF (vtot <= 1.0d-14) CYCLE

          IF (nPiece >= SIZE(pCell)) THEN
            WRITE(Message,'(A,I0,A,I0,A,I0,A,I0,A)') 'An element straddles more than ', &
                SIZE(pCell), ' strands of the ', nCells, ' x ', msub, ' x ', nSegments, ' layout'
            CALL Error('FoilSheetPieces', Message)
            CALL Fatal('FoilSheetPieces', &
                'Lower "Sheet Sublayers" / "Sheet Segments" or refine the coil mesh!')
          END IF
          nPiece = nPiece + 1
          pCell(nPiece) = 0
          pSeg(nPiece)  = 0
          pVol(nPiece)  = vtot
          pBary(:,nPiece) = ctot / vtot
        END DO
      END DO
      RETURN
    END IF

    DO k = kmin, kmax
      DO j = jmin, jmax

        ntet = 1
        tets(:,:,1) = 0._dp
        DO v = 1, 4
          tets(v,v,1) = 1._dp
        END DO

        IF (k > 1) THEN
          plane = aNod - REAL(k-1,dp) * da
          CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
        END IF
        IF (ntet > 0 .AND. k < nCells) THEN
          plane = REAL(k,dp) * da - aNod
          CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
        END IF
        IF (ntet > 0 .AND. j > 1) THEN
          plane = bNod - REAL(j-1,dp) * db
          CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
        END IF
        IF (ntet > 0 .AND. j < nSegments) THEN
          plane = REAL(j,dp) * db - bNod
          CALL ClipTetsByHalfSpace(tets, ntet, plane, MaxTet)
        END IF
        IF (ntet <= 0) CYCLE

        vtot = 0._dp
        ctot = 0._dp
        DO i = 1, ntet
          vol = TetVolumeFraction(tets(:,:,i))
          IF (vol <= 0._dp) CYCLE
          vtot = vtot + vol
          DO v = 1, 4
            ctot = ctot + 0.25_dp * vol * tets(:,v,i)
          END DO
        END DO
        IF (vtot <= 1.0d-14) CYCLE

        ! One element can straddle as many strands as the layout is fine, and
        ! sub-layers multiply that. Say so instead of running off the caller's
        ! buffer.
        IF (nPiece >= SIZE(pCell)) THEN
          WRITE(Message,'(A,I0,A,I0,A,I0,A)') 'An element straddles more than ', SIZE(pCell), &
              ' strands of the ', nCells, ' x ', nSegments, ' layout'
          CALL Error('FoilSheetPieces', Message)
          CALL Fatal('FoilSheetPieces', &
              'Lower "Sheet Sublayers" / "Sheet Segments" or refine the coil mesh!')
        END IF
        nPiece = nPiece + 1
        pCell(nPiece) = k
        pSeg(nPiece)  = j
        pVol(nPiece)  = vtot
        pBary(:,nPiece) = ctot / vtot
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetPieces
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The three tetrahedra a linear wedge is cut into for its strand geometry. Each
!> quadrilateral face is split along the diagonal from its vertex with the
!> smallest global node number (Dompierre et al. 1999), so that two wedges that
!> share a face, also across partitions, cut it the same way and the virtual
!> tetrahedra are conforming with each other and with the tetrahedra around
!> them. Tv(:,s) are the local node numbers of virtual tetrahedron s.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetWedgeTets(Element, Tv)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    INTEGER :: Tv(4,3)

    ! Local node order that puts the smallest global node first, keeping the
    ! wedge's orientation: rotations of the triangles, or a swap of them.
    INTEGER, PARAMETER :: Relabel(6,6) = RESHAPE([ &
        1,2,3,4,5,6,  2,3,1,5,6,4,  3,1,2,6,4,5, &
        4,6,5,1,3,2,  5,4,6,2,1,3,  6,5,4,3,2,1], [6,6])
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: g(6), v(6)

    Mesh => CurrentModel % Mesh
    g = Element % NodeIndexes(1:6)
    IF (ASSOCIATED(Mesh % ParallelInfo % GInterface)) g = Mesh % ParallelInfo % GlobalDOFs(g)
    v = Relabel(:, MINLOC(g, 1))
    IF (MIN(g(v(2)), g(v(6))) < MIN(g(v(3)), g(v(5)))) THEN
      Tv(:,1) = [v(1), v(2), v(3), v(6)]
      Tv(:,2) = [v(1), v(2), v(6), v(5)]
      Tv(:,3) = [v(1), v(5), v(6), v(4)]
    ELSE
      Tv(:,1) = [v(1), v(2), v(3), v(5)]
      Tv(:,2) = [v(1), v(5), v(3), v(6)]
      Tv(:,3) = [v(1), v(5), v(6), v(4)]
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetWedgeTets
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Exact strand decomposition of a linear wedge: the pieces of its three virtual
!> tetrahedra (FoilSheetWedgeTets), each clipped by FoilSheetPieces with the
!> wedge's nodal stack and across values at its four vertices. The stack and
!> across fields are taken linear on every virtual tetrahedron, so the strand
!> interfaces are planes there, the pieces tile the straight tetrahedra, and the
!> strand direction t = grad(stack) x grad(across) is constant on each of them
!> with a continuous normal component across their faces, which keeps the
!> strand source solenoidal as on a tet mesh. A piece keeps its physical
!> volume, its centroid in the wedge's local coordinates (the map is affine on a
!> reference sub-tetrahedron) and the t of its tetrahedron.
!>
!> On a strongly warped wedge one virtual tetrahedron can come out inverted, its
!> orientation opposite to the wedge's: the split folds over itself. It then
!> counts with a negative volume, which keeps the three an exact signed tiling
!> and the strand source solenoidal; with its absolute volume the strand
!> integrals over-counted the fold (DEV-1545).
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetWedgePieces(nCells, nSegments, nSublayers, ff, Element, sStack, &
      sAcross, Q, WithGaps)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSegments, nSublayers
    REAL(KIND=dp) :: ff, sStack(:), sAcross(:)
    TYPE(Element_t), POINTER :: Element
    TYPE(FoilSheetQuad_t) :: Q
    LOGICAL :: WithGaps

    TYPE(Nodes_t), SAVE :: Nodes
    INTEGER :: Tv(4,3), s, i, k, np, n0
    REAL(KIND=dp) :: X(3,4), Ref(3,4), e(3,3), c(3,3,3), det(3), ga(3), gb(3), tt(3), orient

    CALL GetElementNodes(Nodes, Element)
    CALL FoilSheetWedgeTets(Element, Tv)
    Q % Wedge = .TRUE.
    Q % WTv = Tv
    CALL FoilSheetWedgeFlips(Element, Q % WFlip)
    DO s = 1, 3
      DO k = 1, 4
        X(:,k) = [Nodes % x(Tv(k,s)), Nodes % y(Tv(k,s)), Nodes % z(Tv(k,s))]
      END DO
      DO k = 1, 3
        e(:,k) = X(:,k+1) - X(:,1)
      END DO
      ! Gradient of the linear interpolant from its three edge differences:
      ! the columns of c divided by det are the rows of the inverse edge matrix.
      c(:,1,s) = FoilSheetCross(e(:,2), e(:,3))
      c(:,2,s) = FoilSheetCross(e(:,3), e(:,1))
      c(:,3,s) = FoilSheetCross(e(:,1), e(:,2))
      det(s) = SUM(e(:,1) * c(:,1,s))
    END DO
    orient = SIGN(1._dp, SUM(det))
    Q % WVol = orient * det / 6._dp

    n0 = 0
    DO s = 1, 3
      IF (det(s) == 0._dp) CYCLE
      DO k = 1, 4
        Ref(:,k) = [Element % TYPE % NodeU(Tv(k,s)), Element % TYPE % NodeV(Tv(k,s)), &
            Element % TYPE % NodeW(Tv(k,s))]
      END DO
      Q % WGrad(:,2:4,s) = c(:,:,s) / det(s)
      Q % WGrad(:,1,s) = -(Q % WGrad(:,2,s) + Q % WGrad(:,3,s) + Q % WGrad(:,4,s))
      ga = MATMUL(c(:,:,s), sStack(Tv(2:4,s)) - sStack(Tv(1,s))) / det(s)
      gb = MATMUL(c(:,:,s), sAcross(Tv(2:4,s)) - sAcross(Tv(1,s))) / det(s)
      tt = FoilSheetCross(ga, gb)

      CALL FoilSheetPieces(nCells, nSegments, sStack(Tv(:,s)), sAcross(Tv(:,s)), np, &
          Q % pCell(n0+1:), Q % pSeg(n0+1:), Q % pVol(n0+1:), Q % pBary(:,n0+1:), &
          nSublayers, ff, WithGaps)
      DO i = n0+1, n0+np
        Q % pRef(:,i) = MATMUL(Ref, Q % pBary(:,i))
        Q % pAbs(i) = Q % pVol(i) * Q % WVol(s)
        Q % pT(:,i) = tt
        Q % pSub(i) = s
      END DO
      n0 = n0 + np
    END DO
    Q % nItem = n0
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetWedgePieces
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION FoilSheetCross(a, b) RESULT(c)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: a(3), b(3), c(3)

    c(1) = a(2)*b(3) - a(3)*b(2)
    c(2) = a(3)*b(1) - a(1)*b(3)
    c(3) = a(1)*b(2) - a(2)*b(1)
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetCross
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Global orientation of the nine edges of a wedge relative to its edge map,
!> as GetEdgeBasis flips them: -1 where the edge runs from the larger to the
!> smaller global node number.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetWedgeFlips(Element, Flip)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    INTEGER :: Flip(9)
    INTEGER, PARAMETER :: E1(9) = [1,2,3,4,5,6,1,2,3], E2(9) = [2,3,1,5,6,4,4,5,6]
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER :: g(6)

    Mesh => CurrentModel % Mesh
    g = Element % NodeIndexes(1:6)
    IF (ASSOCIATED(Mesh % ParallelInfo % GInterface)) g = Mesh % ParallelInfo % GlobalDOFs(g)
    Flip = 1
    WHERE (g(E2) < g(E1)) Flip = -1
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetWedgeFlips
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> (t, W_j) at item t of a wedge, assembled on its virtual tetrahedron and
!> mapped to the nine wedge edge dofs. A field of the wedge's edge space is
!> carried to the virtual tetrahedra by its line integrals along their edges,
!> which are the wedge's own edges or diagonals of its quadrilateral faces;
!> the coupling of a strand is the transpose of that interpolation applied to
!> its Whitney integrals on the virtual tetrahedra. A gradient of a wedge nodal
!> function interpolates to the gradient of the linear interpolant of its
!> vertex values, so the strand source is exactly solenoidal against the AV
!> solver's nodal space even where the wedge is not affine, which the value of
!> the wedge edge functions at the piece centroid is not. For the classic
!> lowest order edge basis (GetEdgeBasis) only.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetWedgeCoupling(Q, t, tvec, cpl)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: t
    REAL(KIND=dp) :: tvec(3), cpl(9)
    INTEGER :: s, p, q2
    REAL(KIND=dp) :: lam(4), wt(3)

    s = Q % pSub(t)
    lam = Q % pBary(:,t)
    cpl = 0._dp
    DO p = 1, 3
      DO q2 = p+1, 4
        wt = lam(p) * Q % WGrad(:,q2,s) - lam(q2) * Q % WGrad(:,p,s)
        cpl = cpl + 0.5_dp * WedgePairInt2(:, Q % WTv(p,s), Q % WTv(q2,s)) * SUM(tvec * wt)
      END DO
    END DO
    cpl = cpl * Q % WFlip
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetWedgeCoupling
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> (t, W_j) at quadrature item t for the ncdofs edge dofs of the element: the
!> value of the edge functions at the point, or on a wedge with the classic
!> lowest order edge basis (Classic) the mapped virtual tetrahedron integrals
!> of FoilSheetWedgeCoupling.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetQuadCoupling(Q, t, tvec, WBasis, ncdofs, Classic, cpl)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: t, ncdofs
    REAL(KIND=dp) :: tvec(3), WBasis(:,:), cpl(:)
    LOGICAL :: Classic
    INTEGER :: j

    IF (Q % Exact .AND. Q % Wedge .AND. Classic .AND. ncdofs == 9) THEN
      CALL FoilSheetWedgeCoupling(Q, t, tvec, cpl(1:9))
    ELSE
      DO j = 1, ncdofs
        cpl(j) = SUM(WBasis(j,:) * tvec)
      END DO
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetQuadCoupling
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Gradient of a nodal field at quadrature item t: of its interpolation, or on
!> a wedge of the linear interpolant of its vertex values on the virtual
!> tetrahedron, which makes a strand's flux of grad(W) its exact
!> Delta(stack) Delta(across) as on a tet mesh.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetQuadGradient(Q, t, vals, dBasisdx, n) RESULT(g)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: t, n
    REAL(KIND=dp) :: vals(:), dBasisdx(:,:), g(3)
    INTEGER :: s, p

    IF (Q % Exact .AND. Q % Wedge) THEN
      s = Q % pSub(t)
      g = 0._dp
      DO p = 1, 4
        g = g + vals(Q % WTv(p,s)) * Q % WGrad(:,p,s)
      END DO
    ELSE
      g = MATMUL(vals(1:n), dBasisdx(1:n,:))
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetQuadGradient
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Set up the strand quadrature of one element. By default the element is cut
!> exactly along the strand interfaces and each piece is integrated at its
!> centroid, which is exact because every strand integrand is affine on a linear
!> tet. 'Sheet Integration Points' > 0 selects an ordinary Gauss rule with the
!> strand picked at the point instead: the fallback for coil meshes that are not
!> linear tetrahedra. It is not a substitute for the clipping, because on a mesh
!> whose elements are as large as the strands it mis-estimates the strand volume
!> fractions by percents and leaves the assembled source that far from
!> solenoidal.
!------------------------------------------------------------------------------
!> Nodal values of a complex component keyword, given as 'name' and 'name im'.
!> A missing part reads as zero, and Found is true when either was given.
!------------------------------------------------------------------------------
  SUBROUTINE GetComponentCmplxNodal(CompParams, Name, n, re, im, Found)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    CHARACTER(*) :: Name
    INTEGER :: n
    REAL(KIND=dp) :: re(:), im(:)
    LOGICAL :: Found

    REAL(KIND=dp), POINTER CONTIG :: p(:)
    LOGICAL :: FoundIm

    p => GetReal(CompParams, Name, Found)
    IF (Found) THEN
      re(1:n) = p(1:n)
    ELSE
      re(1:n) = 0._dp
    END IF

    p => GetReal(CompParams, Name//' im', FoundIm)
    IF (FoundIm) THEN
      im(1:n) = p(1:n)
    ELSE
      im(1:n) = 0._dp
    END IF

    Found = Found .OR. FoundIm
!------------------------------------------------------------------------------
  END SUBROUTINE GetComponentCmplxNodal
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetQuadrature(Comp, CompParams, Element, nn, sStack, sAcross, Q)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Component_t) :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    INTEGER :: nn
    REAL(KIND=dp) :: sStack(:), sAcross(:)
    TYPE(FoilSheetQuad_t) :: Q

    CALL FoilSheetLayoutQuadrature(Comp % nCells, Comp % nSegments, Comp % nSublayers, &
        Comp % FillFactor, CompParams, Element, nn, sStack, sAcross, Q)
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetQuadrature
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The same for a caller that knows the strand layout but holds no component,
!> the post processing being the one. WithGaps asks for the insulation pieces
!> as well (see FoilSheetPieces) and Fallback lets a caller with a Gauss rule
!> of its own take the element back instead of dying on it.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetLayoutQuadrature(nCells, nSegments, nSublayers, ff, CompParams, &
      Element, nn, sStack, sAcross, Q, WithGaps, Fallback)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nCells, nSegments, nSublayers, nn
    REAL(KIND=dp) :: ff
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp) :: sStack(:), sAcross(:)
    TYPE(FoilSheetQuad_t) :: Q
    LOGICAL, OPTIONAL :: WithGaps, Fallback

    INTEGER :: ngp
    LOGICAL :: Found, Gaps, LetGo

    Gaps = .FALSE.
    IF (PRESENT(WithGaps)) Gaps = WithGaps
    LetGo = .FALSE.
    IF (PRESENT(Fallback)) LetGo = Fallback

    ngp = GetInteger(CompParams, 'Sheet Integration Points', Found)
    IF (.NOT. Found) ngp = 0

    Q % Exact = (ngp <= 0)
    Q % Wedge = .FALSE.
    IF (Q % Exact) THEN
      IF (nn == 6 .AND. Element % TYPE % ElementCode == 706) THEN
        CALL FoilSheetWedgePieces(nCells, nSegments, nSublayers, ff, Element, sStack, &
            sAcross, Q, Gaps)
        RETURN
      END IF
      IF (nn /= 4 .OR. Element % TYPE % ElementCode /= 504) THEN
        IF (LetGo) THEN
          Q % Exact = .FALSE.
          Q % nItem = 0
          RETURN
        END IF
        CALL Fatal('FoilSheetQuadrature', &
            'Exact strand clipping needs linear tetrahedra or wedges; set "Sheet Integration '// &
            'Points" to integrate this coil mesh with a Gauss rule instead!')
      END IF
      CALL FoilSheetPieces(nCells, nSegments, sStack(1:4), sAcross(1:4), &
          Q % nItem, Q % pCell, Q % pSeg, Q % pVol, Q % pBary, nSublayers, ff, Gaps)
    ELSE IF (LetGo) THEN
      Q % nItem = 0
    ELSE
      Q % IP = GaussPoints(Element, np=ngp)
      Q % nItem = Q % IP % n
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetLayoutQuadrature
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Local coordinates of quadrature item t: the centroid of the clipped piece or
!> the Gauss point of the fallback rule.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetQuadPoint(Q, t, u, v, w)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: t
    REAL(KIND=dp) :: u, v, w

    IF (Q % Exact .AND. Q % Wedge) THEN
      u = Q % pRef(1,t); v = Q % pRef(2,t); w = Q % pRef(3,t)
    ELSE IF (Q % Exact) THEN
      u = Q % pBary(2,t); v = Q % pBary(3,t); w = Q % pBary(4,t)
    ELSE
      u = Q % IP % U(t); v = Q % IP % V(t); w = Q % IP % W(t)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetQuadPoint
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Integration weight of quadrature item t, given the Jacobian at its point.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetQuadWeight(Q, t, detJ) RESULT(wgt)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: t
    REAL(KIND=dp) :: detJ, wgt

    IF (Q % Exact .AND. Q % Wedge) THEN
      wgt = Q % pAbs(t)
    ELSE IF (Q % Exact) THEN
      wgt = Q % pVol(t) * detJ / 6._dp
    ELSE
      wgt = Q % IP % s(t) * detJ
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetQuadWeight
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Strand direction at quadrature item t: the one of the element (see
!> FoilSheetDirection), or on a wedge the constant one of the virtual
!> tetrahedron the piece lies in, which is what keeps the source solenoidal.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetQuadDirection(Q, t, sStack, sAcross, dBasisdx, n, sgn) RESULT(tv)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: t, n
    REAL(KIND=dp) :: sStack(:), sAcross(:), dBasisdx(:,:), sgn, tv(3)

    IF (Q % Exact .AND. Q % Wedge) THEN
      tv = sgn * Q % pT(:,t)
    ELSE
      tv = FoilSheetDirection(sStack, sAcross, dBasisdx, n, sgn)
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetQuadDirection
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Strand of quadrature item t: the band index along the stack and the segment
!> across it. A band index of zero means the point lies in the insulation margin
!> of a turn and belongs to no strand.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetQuadStrand(Q, Comp, t, sStack, sAcross, Basis, nn, kc, js)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    TYPE(Component_t) :: Comp
    INTEGER :: t, nn, kc, js
    REAL(KIND=dp) :: sStack(:), sAcross(:), Basis(:)

    CALL FoilSheetLayoutQuadStrand(Q, Comp % nCells, Comp % nSegments, Comp % nSublayers, &
        Comp % FillFactor, t, sStack, sAcross, Basis, nn, kc, js)
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetQuadStrand
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The same for a caller that knows the strand layout but holds no component.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetLayoutQuadStrand(Q, nCells, nSegments, nSublayers, ff, t, &
      sStack, sAcross, Basis, nn, kc, js)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(FoilSheetQuad_t) :: Q
    INTEGER :: nCells, nSegments, nSublayers, t, nn, kc, js
    REAL(KIND=dp) :: ff, sStack(:), sAcross(:), Basis(:)

    INTEGER :: idummy

    js = 0
    IF (Q % Exact) THEN
      kc = Q % pCell(t); js = Q % pSeg(t)
    ELSE
      kc = FoilSheetBandIndex(nCells, nSublayers, ff, SUM(sStack(1:nn)*Basis(1:nn)))
      IF (kc <= 0) RETURN
      CALL FoilSheetStrand(1, nSegments, 0._dp, SUM(sAcross(1:nn)*Basis(1:nn)), idummy, js)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetLayoutQuadStrand
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> DC resistance of a foil sheet component, the r_component it publishes: the
!> DC loss of the strand currents the model carries, over the terminal current
!> squared. At DC the strand row gives c_kj = sigma f V_k g_kj / gres_kj, so a
!> strand is the conductance sigma g_kj^2 / gres_kj on its cell voltage, with
!> g = int t.grad(W) and gres = int |t|^2 over the strand. The strands of a
!> cell (its segments across the turn and its sub-layers through it) are in
!> parallel and the cells, m_k turns each, in series:
!>   R = sum_k m_k^2 / (sigma f sum_j g_kj^2 / gres_kj),
!> sigma being the DC sheet conductivity (ff*sigma for one band per turn, the
!> copper one for copper only bands, whose width carries the fill factor) and
!> f the Circuit Equation Voltage Factor. Where t is uniform this is the
!> uniform-J value N_j^2 V / (ff sigma f); a turn whose width varies around the
!> loop carries a current density that follows the width, and 'Electrode Area'
!> is then just one of its sections, so N_j is no measure of it.
!> Called after CheckFoilSheetStrands has reduced the strand fluxes, so that
!> every partition publishes the same whole-component value.
!------------------------------------------------------------------------------
  SUBROUTINE ComputeFoilSheetDcResistance(Comp, CompParams)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Component_t) :: Comp
    TYPE(ValueList_t), POINTER :: CompParams

    REAL(KIND=dp) :: sdc, gk, r
    INTEGER :: k, ls, j, ind, nw
    LOGICAL :: Found

    ! One array reduction with a length that is the same on every partition, as
    ! in CheckFoilSheetStrands.
    nw = 0
    IF (ALLOCATED(Comp % StrandResWeight)) nw = SIZE(Comp % StrandResWeight)
    nw = ParallelReduction(nw, 2)
    Comp % Resistance = 0._dp
    IF (nw <= 0) RETURN
    IF (.NOT. ALLOCATED(Comp % StrandResWeight)) THEN
      ALLOCATE(Comp % StrandResWeight(nw))
      Comp % StrandResWeight = 0._dp
    END IF
    CALL FoilSheetSumOverPartitions(Comp % StrandResWeight(1:nw))
    IF (.NOT. ALLOCATED(Comp % StrandWeight)) RETURN
    IF (SIZE(Comp % StrandWeight) /= nw) RETURN

    sdc = GetConstReal(CompParams, 'Foil Sheet Sigma DC', Found)
    IF (.NOT. Found .OR. sdc <= 0._dp) sdc = Comp % SigmaRef

    r = 0._dp
    DO k = 1, Comp % nCells
      gk = 0._dp
      DO ls = 1, Comp % nSublayers
        DO j = 1, Comp % nSegments
          ind = ((k-1) * Comp % nSublayers + ls - 1) * Comp % nSegments + j
          IF (Comp % StrandResWeight(ind) > 0._dp) &
              gk = gk + Comp % StrandWeight(ind)**2 / Comp % StrandResWeight(ind)
        END DO
      END DO
      IF (gk > 0._dp) r = r + REAL(Comp % foilsPerCell, dp)**2 / gk
    END DO
    Comp % Resistance = r / (sdc * Comp % VoltageFactor)
!------------------------------------------------------------------------------
  END SUBROUTINE ComputeFoilSheetDcResistance
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> A lumped component has one current and one voltage dof and no elements.
!------------------------------------------------------------------------------
  LOGICAL FUNCTION IsLumpedComponent(Comp)
!------------------------------------------------------------------------------
    TYPE(Component_t) :: Comp

    IsLumpedComponent = Comp % ComponentType == 'resistor' .OR. Comp % ComponentType == 'diode' &
        .OR. Comp % ComponentType == 'switch'
!------------------------------------------------------------------------------
  END FUNCTION IsLumpedComponent
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> A massive coil may meet the circuit at its terminal faces instead of through the
!> W potential. InitTerminalCouplings decides this, once for all solvers.
!------------------------------------------------------------------------------
  FUNCTION ComponentTerminalCoupled(CompParams) RESULT(Coupled)
!------------------------------------------------------------------------------
    TYPE(ValueList_t), POINTER :: CompParams
    LOGICAL :: Coupled
    LOGICAL :: Found

    Coupled = .FALSE.
    IF (.NOT. ASSOCIATED(CompParams)) RETURN
    Coupled = ListGetLogical(CompParams, 'Terminal Coupling Active', Found)
!------------------------------------------------------------------------------
  END FUNCTION ComponentTerminalCoupled
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The circuit potentials of the terminal dofs: Tie is the ValueId of the circuit
!> variable a nodal dof is tied to, -1 at ground, 0 elsewhere; its potential is
!> Factor times the variable.
!------------------------------------------------------------------------------
  SUBROUTINE GetTerminalTies(Ckt, Tie, Factor)
!------------------------------------------------------------------------------
    TYPE(CircuitModel_t), POINTER :: Ckt
    INTEGER :: Tie(:)
    REAL(KIND=dp) :: Factor(:)
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: p, c

    Tie = 0
    Factor = 1._dp
    DO p = 1, Ckt % n_Circuits
      DO c = 1, Ckt % Circuits(p) % n_comp
        Comp => Ckt % Circuits(p) % Components(c)
        IF (.NOT. ALLOCATED(Comp % PlusDofs)) CYCLE
        Tie(Comp % PlusDofs) = -1
        IF (ASSOCIATED(Comp % PlusVar)) Tie(Comp % PlusDofs) = Comp % PlusVar % ValueId
        IF (ASSOCIATED(Comp % PlusVar, Comp % vvar)) Factor(Comp % PlusDofs) = Comp % VoltageFactor
        Tie(Comp % MinusDofs) = -1
        IF (ASSOCIATED(Comp % MinusVar)) Tie(Comp % MinusDofs) = Comp % MinusVar % ValueId
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE GetTerminalTies
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Spreads the node marks Mark > 0 to the copies of the nodes on the other
!> partitions. The global numbers are gathered over the ranks ParallelReduction
!> sums over. Not with ParallelSumNodalVector: in the circuit solver, which has no
!> matrix, its neighbour exchange runs on the neighbour lists of whichever solver
!> ran last on each rank, and hung.
!------------------------------------------------------------------------------
  SUBROUTINE SpreadNodeMarks(Mesh, Mark)
!------------------------------------------------------------------------------
    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp) :: Mark(:)
    INTEGER, ALLOCATABLE :: LocIds(:), AllIds(:), Order(:), Counts(:), Displ(:)
    INTEGER :: i, nLoc, nAll, nPE, comm, ierr

    comm = ParEnv % ActiveComm
    IF (COUNT(ParEnv % Active) <= 0) comm = ELMER_COMM_WORLD
    CALL MPI_COMM_SIZE(comm, nPE, ierr)
    ALLOCATE(Counts(nPE), Displ(nPE))
    nLoc = COUNT(Mark(1:Mesh % NumberOfNodes) > 0._dp)
    ALLOCATE(LocIds(MAX(nLoc,1)))
    LocIds(1:nLoc) = PACK(Mesh % ParallelInfo % GlobalDOFs(1:Mesh % NumberOfNodes), &
        Mark(1:Mesh % NumberOfNodes) > 0._dp)
    CALL MPI_ALLGATHER(nLoc, 1, MPI_INTEGER, Counts, 1, MPI_INTEGER, comm, ierr)
    nAll = SUM(Counts)
    Displ(1) = 0
    DO i = 2, nPE
      Displ(i) = Displ(i-1) + Counts(i-1)
    END DO
    ALLOCATE(AllIds(MAX(nAll,1)), Order(MAX(nAll,1)))
    AllIds = 0
    Order = 0
    CALL MPI_ALLGATHERV(LocIds, nLoc, MPI_INTEGER, AllIds, Counts, Displ, MPI_INTEGER, comm, ierr)
    CALL SortI(nAll, AllIds, Order)
    DO i = 1, Mesh % NumberOfNodes
      IF (SearchI(nAll, AllIds, Mesh % ParallelInfo % GlobalDOFs(i)) > 0) Mark(i) = 1._dp
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE SpreadNodeMarks
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Nodal dofs (Perm numbering) of the nodes of boundary condition BCid, on every
!> partition that holds such a node, also where it has no face of the boundary.
!------------------------------------------------------------------------------
  SUBROUTINE GetBoundaryNodalDofs(BCid, Mesh, Perm, Dofs)
!------------------------------------------------------------------------------
    INTEGER :: BCid
    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER, POINTER :: Perm(:)
    INTEGER, ALLOCATABLE :: Dofs(:)
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), ALLOCATABLE :: Mark(:)
    LOGICAL, ALLOCATABLE :: Seen(:)
    INTEGER :: t, n, i, j

    ALLOCATE(Mark(Mesh % NumberOfNodes))
    Mark = 0._dp
    DO t = Mesh % NumberOfBulkElements + 1, &
        Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
      Element => Mesh % Elements(t)
      IF (GetBCId(Element) /= BCid) CYCLE
      n = Element % TYPE % NumberOfNodes
      Mark(Element % NodeIndexes(1:n)) = 1._dp
    END DO
    IF (ParEnv % PEs > 1 .AND. .NOT. Mesh % SingleMesh) CALL SpreadNodeMarks(Mesh, Mark)

    ! A conforming boundary gives two nodes one dof, possibly of opposite sign.
    IF (ASSOCIATED(Mesh % PeriodicPerm)) THEN
      DO i = 1, Mesh % NumberOfNodes
        j = Mesh % PeriodicPerm(i)
        IF (j <= 0) CYCLE
        IF (j > Mesh % NumberOfNodes) CYCLE
        IF (Mark(i) > 0._dp .OR. Mark(j) > 0._dp) CALL Fatal('GetBoundaryNodalDofs', &
            'Boundary condition '//I2S(BCid)//' is a circuit terminal that touches a conforming boundary')
      END DO
    END IF

    ! The nodal slots come first in Perm, MaxNDOFs of them for every node.
    ALLOCATE(Seen(MAX(0,MAXVAL(Perm))))
    Seen = .FALSE.
    DO i = 1, Mesh % NumberOfNodes
      j = Perm(Mesh % MaxNDOFs * (i-1) + 1)
      IF (Mark(i) > 0._dp .AND. j > 0) Seen(j) = .TRUE.
    END DO
    Dofs = PACK([(i, i=1,SIZE(Seen))], Seen)
!------------------------------------------------------------------------------
  END SUBROUTINE GetBoundaryNodalDofs
!------------------------------------------------------------------------------


END MODULE CircuitUtils


MODULE CircuitsMod

  USE DefUtils
  USE CircuitUtils
  IMPLICIT NONE

  ! Relative difference of the loop current that the two cut branches of a
  ! closed solid coil may measure. Each branch loses the share of the loop
  ! resistance of its own Dirichlet layer, the circulation excess Circ-1, and
  ! clean cuts differ by 0.02-0.27 of that share: 0.01-0.2 % on meshes with a
  ! few elements across the wire, 2.2 % on the coarse ring of the closed massive
  ! tests. A cut along the wire gave 1.3-1.5 times the share, 5.9-18 %, and
  ! inflates the share itself, hence the cap. "Coil Cut Disagreement Limit"
  ! overrides it for meshes too coarse or too graded along the wire for that.
  REAL(KIND=dp), PARAMETER :: MinCutBranchMismatch = 0.01_dp, &
      MaxCutBranchMismatch = 0.03_dp, CutLayerShareMismatch = 0.5_dp

  ! Automatic foil sheet cells (FoilSheetAutoCells) are one per turn above 0 Hz while the cells x
  ! segments of all foil sheet components stay within FOIL_SHEET_AUTO_CELL_STRANDS, else the budget
  ! left by explicit cells is shared in proportion to the turns (FoilSheetStrandPlan): lumped turns
  ! share one current distribution and lose the gap loss of the turn next to the gap (10-turn pot
  ! core vs FEMM at 50 Hz: innermost foil turn -20 %, R -1.3 %; two lumped cells at 1 kHz: R -24 to
  ! -34 %). Past the budget the cells shrink to fit it, but never below the stack skin depth rule
  ! of before (cells at most FOIL_SHEET_CELL_SKIN_DEPTHS delta_h thick). DEV-1554, LayerRule_2026-10-06.
  ! Strand budget: the cost follows the strands of the whole model (Oil-Immersed template, 6 x 120
  ! turns x 40 segments at 50 Hz: 25 x the time, 5.7 x the memory of 2 cells, loss +0.009 %), and
  ! the 10-turn pot core needs 10 x 40 to keep one cell per turn.
  INTEGER, PARAMETER :: FOIL_SHEET_AUTO_CELL_STRANDS = 500
  ! Lumping error ~ (cell/delta_h)^2: 2.9 % at 0.55 on a 1 mm gap next to the winding (DEV-1545).
  REAL(KIND=dp), PARAMETER :: FOIL_SHEET_CELL_SKIN_DEPTHS = 0.55_dp

  ! Automatic sub-layers (FoilSheetAutoSublayers) of a winding stacked along Alpha (foil): three
  ! for 0.5 < t/delta <= FOIL_SHEET_SUBLAYER_FOIL_MAX_RATIO, one above, whatever the mesh. Forced
  ! 1/3/5-layer runs of four foils (ff 0.2-1.0) on four meshes vs FEMM: one layer -4 to +15 % above
  ! 1.5 and stable across the four meshes, sub-layers there up to +130 % (an element spans several bands); three
  ! layers -2 to +9 % below 1.5, where one layer was up to +40 % on thin foil. DEV-1554,
  ! LayerRule_2026-10-06.
  REAL(KIND=dp), PARAMETER :: FOIL_SHEET_SUBLAYER_FOIL_MAX_RATIO = 1.5_dp

  ! Winding stacked along Beta (edgewise flat wire): sub-layers on elements past one skin depth stay
  ! while the element is at most 2 skin depths and 2.3 sub-layers thick. 40 pot-core points vs
  ! FEMM: kept within 6 %, vetoed ones 6-54 % high or past two skin depths; one layer per turn was
  ! 10-23 % low on edgewise flat wire between one and two skin depths. The element size is the mean
  ! V^(1/3), about half the element extent across the stack on tet meshes, so in extent these
  ! limits are about 4 skin depths and 4.6 sub-layers (LayerRule_2026-10-06).
  REAL(KIND=dp), PARAMETER :: FOIL_SHEET_SUBLAYER_ELEMENT_SKIN_DEPTHS = 2.0_dp
  REAL(KIND=dp), PARAMETER :: FOIL_SHEET_SUBLAYER_ELEMENT_LAYERS = 2.3_dp

  ! Ends of a sheet winding's direction field (SetSheetFieldRanges) this close to
  ! an integer are that integer, the face value of the chain numbering: a Laplace
  ! field overshoots its Dirichlet values on meshes without a discrete maximum
  ! principle, and the winding still ends at those values.
  REAL(KIND=dp), PARAMETER :: SHEET_FIELD_END_SNAP = 0.05_dp
  ! A narrower span is a direction field that is missing or constant over the winding.
  REAL(KIND=dp), PARAMETER :: SHEET_FIELD_MIN_SPAN = 1.0e-6_dp

  ! The flux of a stranded coil's direction field through its electrode (StrandedElectrodeFlux)
  ! is within a few % of the electrode face area, or above it in a thick ring (DEV-1624). Far
  ! below it the electrode is no end face of the coil, e.g. an inner section whose two sides
  ! cancel, and the face area stays.
  REAL(KIND=dp), PARAMETER :: STRANDED_FLUX_MIN_AREA_RATIO = 0.5_dp

CONTAINS

!------------------------------------------------------------------------------
  SUBROUTINE AllocateCircuitsList()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: slen,n_Circuits
    CHARACTER(:), ALLOCATABLE :: cmd
    CHARACTER(LEN=MAX_NAME_LEN) :: name

    ! Read Circuit definitions from MATC:
    ! ----------------------------------
    ! Through the prefix, as every read of a circuit definition is.
    n_Circuits = NINT(GetMatcReal(TRIM(CircuitMatcPrefix())//'Circuits'))
    CurrentModel % CircuitModel % n_Circuits = n_Circuits

    IF( ASSOCIATED( CurrentModel % CircuitModel % Circuits ) ) THEN
      IF( SIZE( CurrentModel % CircuitModel % Circuits ) == n_Circuits ) THEN
        CALL Info('AllocateCircuitList','Circuit list already allocated!')
      ELSE
        ! This used to warn that it was deallocating the list and then keep it,
        ! leaving every later index out of range. There is no safe way to drop it
        ! either, since the circuits are referenced from Model % CircuitModel % Circuits and from
        ! each Circuit % Asolver, so refuse instead.
        CALL Fatal('AllocateCircuitList','Circuit list already allocated with '//&
            I2S(SIZE(CurrentModel % CircuitModel % Circuits))//' circuits, cannot resize to '//I2S(n_Circuits))
      END IF
    END IF

    IF(.NOT. ASSOCIATED(CurrentModel % CircuitModel % Circuits ) ) THEN
      ALLOCATE( CurrentModel % CircuitModel % Circuits(n_Circuits) )
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE AllocateCircuitsList
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION CountNofCircVarsOfType(CId, Var_type) RESULT (nofc)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nofc, char_len, slen, CId, i
    CHARACTER(LEN=*) :: Var_type
    CHARACTER(:), ALLOCATABLE :: cmd
    CHARACTER(LEN=MAX_NAME_LEN) :: name
    TYPE(Circuit_t), POINTER :: Circuit

    Circuit => CurrentModel % CircuitModel % Circuits(CId)

    nofc = 0

    char_len = LEN_TRIM(Var_type)
    DO i=1,Circuit % n
      slen = Matc(TRIM(CktSym(CId,'name.'//i2s(i))),name)
      IF(name(1:char_len) == Var_type(1:char_len)) nofc = nofc + 1
    END DO

!------------------------------------------------------------------------------
  END FUNCTION CountNofCircVarsOfType
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION CountNofCircComponents(CId, nofvar) RESULT (nofc)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: nofc, nofvar, slen, CId, i, j, CompId, ibracket
    INTEGER :: ComponentIDs(nofvar)
    TYPE(Circuit_t), POINTER :: Circuit
    CHARACTER(:), ALLOCATABLE :: cmd
    CHARACTER(LEN=MAX_NAME_LEN) :: name

    nofc = 0
    ComponentIDs = -1

    Circuit => CurrentModel % CircuitModel % Circuits(CId)


    DO i=1,Circuit % n
      slen = Matc(TRIM(CktSym(CId,'name.'//i2s(i))),name)

      IF(isComponentName(name,slen)) THEN
        DO ibracket=1,slen
          IF(name(ibracket:ibracket)=='(') EXIT
        END DO

        DO j=ibracket+1,slen
          IF(name(j:j)==')') EXIT
        END DO

        READ(name(ibracket+1:j-1),*) CompId

        IF (.NOT. ANY(ComponentIDs == CompID)) nofc = nofc + 1
        ComponentIDs(i) = CompId
      END IF

    END DO

!------------------------------------------------------------------------------
  END FUNCTION CountNofCircComponents
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
FUNCTION isComponentName(name, len) RESULT(L)
!------------------------------------------------------------------------------
   CHARACTER(LEN=*) :: name
   INTEGER :: len
   LOGICAL :: L

   L = .FALSE.
   IF(len<12) RETURN
   IF(name(1:12)=='i_component(' .OR. &
      name(1:12)=='v_component(') THEN
     L = .TRUE.
   ELSE IF(len>=14) THEN
     ! Needs its own guard: 14 characters were read behind a check for 12.
     L = (name(1:14)=='phi_component(')
   END IF
!------------------------------------------------------------------------------
END FUNCTION isComponentName
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE ReadCircuitVariables(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: slen, ComponentId,i,j,CId, CompInd, nofc, ibracket
    LOGICAL :: Found
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(CircuitVariable_t), POINTER :: CVar
    ! Not initialized in the declaration: that would give it an implicit SAVE and
    ! carry a value over from the previous component, which combined with the
    ! aliasing below made the outcome depend on the order the variables are read.
    LOGICAL :: LondonEquations
    CHARACTER(:), ALLOCATABLE :: cmd
    CHARACTER(LEN=MAX_NAME_LEN) :: name

    LondonEquations = .FALSE.

    Circuit => CurrentModel % CircuitModel % Circuits(CId)

    nofc = SIZE(Circuit % Components)
    DO i=1,nofc
      Circuit % Components(i) % ComponentId = 0
    END DO

    CompInd = 0
    DO i=1,Circuit % n
      slen = Matc(TRIM(CktSym(CId,'name.'//i2s(i))),name)
      Circuit % names(i) = name(1:slen)

      CVar => Circuit % CircuitVariables(i)
      CVar % isIvar = .FALSE.
      CVar % isVvar = .FALSE.
      CVar % Component => Null()

      IF(isComponentName(name,slen)) THEN
        DO ibracket=1,slen
          IF(name(ibracket:ibracket)=='(') EXIT
        END DO

        DO j=ibracket+1,slen
          IF(name(j:j)==')') EXIT
        END DO
        READ(name(ibracket+1:j-1),*) ComponentId

        CVar % BodyId = ComponentId

        DO j=1,nofc
          Cvar % Component => Circuit % Components(j)
          IF(CVar % Component % ComponentId==ComponentId) EXIT
        END DO

        IF(CVar % Component % ComponentID /= ComponentId ) THEN
          CompInd = CompInd + 1
          CVar % Component => Circuit % Components(CompInd)
        END IF

        Cvar % Component % ComponentId = ComponentId

        SELECT CASE (name(1:ibracket))
        CASE('i_component(')
          CVar % isIvar = .TRUE.
          CVar % Component % ivar => CVar
        CASE('v_component(')
          ! Was passing LondonEquations as both the assignment target and the
          ! Found argument, i.e. aliasing an INTENT(OUT) dummy with the variable
          ! being assigned. It happened to work because the assignment lands
          ! after the call, but the value it read back was the Found flag rather
          ! than a default, so use a separate flag.
          LondonEquations = ListGetLogical(CurrentModel % Components (ComponentId) % Values, &
                                           'London Equations', Found)
          IF(.NOT. Found) LondonEquations = .FALSE.
          IF (.NOT. LondonEquations) THEN
            CVar % isVvar = .TRUE.
            CVar % Component % vvar => CVar
          ELSE
            Cvar % Component => Null()
            CVar % isIvar = .FALSE.
            CVar % isVvar = .FALSE.
            CVar % dofs = 1
            CVar % pdofs = 0
            CVar % BodyId = 0
          END IF
        CASE('phi_component(')
          ! London equations lead to driving the a-formulation
          ! with the so called node flux. Thus we replace 'v_component'
          ! variable with phi_component:
          ! (beta a, phi') + phi_component(1) (beta grad phi_0, grad phi') = i_component(1)
          !--------------------------------------------------------------------------------
          CVar % isVvar = .TRUE.
          CVar % Component % vvar => CVar
        CASE DEFAULT
          CALL Fatal('Circuits_Init()', 'Circuit variable should be either i_component or v_component!')
        END SELECT
      ELSE
          CVar % isIvar = .FALSE.
          CVar % isVvar = .FALSE.
          CVar % dofs = 1
          CVar % pdofs = 0
          CVar % BodyId = 0
      END IF
    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE ReadCircuitVariables
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  FUNCTION GetNofCircVariables(CId) RESULT(n)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId, n, slen
    TYPE(Circuit_t), POINTER :: Circuit

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    Circuit % n = NINT(GetMatcReal(TRIM(CktSym(CId,'variables'))))
    n = Circuit % n
!------------------------------------------------------------------------------
  END FUNCTION GetNofCircVariables
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE AllocateCircuit(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId,n
    TYPE(Circuit_t), POINTER :: Circuit

    Circuit => CurrentModel % CircuitModel % Circuits(CId)

    n = Circuit % n

    ALLOCATE(Circuit % ComponentIds(n))
    ALLOCATE(Circuit % CircuitVariables(n), Circuit % Perm(n))
    ALLOCATE(Circuit % names(n), Circuit % source(n))
    ALLOCATE(Circuit % A(n,n), Circuit % B(n,n), &
             Circuit % Mre(n,n), Circuit % Mim(n,n)  )
    Circuit % ComponentIds = 0
    Circuit % names = ' '
    Circuit % A = 0._dp
    Circuit % B = 0._dp
    Circuit % Mre = 0._dp
    Circuit % Mim = 0._dp

!------------------------------------------------------------------------------
  END SUBROUTINE AllocateCircuit
!------------------------------------------------------------------------------

!-------------------------------------------------------------------
 SUBROUTINE SetBoundaryAreasToValueLists()
!-------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Valuelist_t), POINTER :: BC
    REAL(KIND=dp), ALLOCATABLE :: BoundaryAreas(:)
    REAL(KIND=dp) :: area
    INTEGER :: Active, t0, t, i, BCid, n, nBC
    INTEGER, POINTER :: ChildBCs(:)
    LOGICAL :: Found
    LOGICAL :: Parallel

    Mesh => CurrentModel % Mesh

    ! Boundary areas are element integrals, so this is the partitioned-mesh
    ! question and not Solver % Parallel, which it used to ask.
    Parallel = CircuitsPartitionedMesh()

    ! Not all boundary elements are associated to a BC.
    ! Some may also be created by extrusion.
    t0 = Mesh % NumberOfBulkElements
    nBC = 0
    DO t=1,Mesh % NumberOfBoundaryElements
      Element => Mesh % Elements(t0+t)
      IF(ASSOCIATED(Element % BoundaryInfo) ) THEN
        nBC = MAX(nBC, Element % BoundaryInfo % Constraint )
      END IF
    END DO

    nBC = MAX(nBC,CurrentModel % NumberOfBCs)
    nBC = ParallelReduction(nBC,2)

    ALLOCATE( BoundaryAreas(nBC) )
    BoundaryAreas = 0.0_dp

    DO i=1, CurrentModel % NumberOfBcs
       BC => CurrentModel % BCs(i) % Values
       IF (.NOT. ASSOCIATED(BC) ) CALL Fatal('SetBoundaryAreasToValueLists', 'Boundary not found!')
       CALL ListAddInteger(BC, 'Boundary Id', i)
    END DO

    Active = GetNOFBoundaryElements()
    DO t=1,Active
       Element => GetBoundaryElement(t)

       BC=>GetBC()
       IF (ASSOCIATED(BC) ) THEN
         BCid = GetInteger(BC, 'Boundary Id', Found)
       ELSE
         BCid = Element % BoundaryInfo % Constraint
       END IF

       IF( BCid > 0 ) THEN
         n = GetElementNOFNodes()
         BoundaryAreas(BCid) = BoundaryAreas(BCid) + ElementAreaNoAxisTreatment(Mesh, Element, n)
       END IF
     END DO

     IF( Parallel ) THEN
       DO i=1, nBC
         BoundaryAreas(i) = ParallelReduction(BoundaryAreas(i))
       END DO
     END IF

     IF( InfoActive(25) ) THEN
       DO i=1,nBC
         PRINT *,'A(i)',i,i<=CurrentModel % NumberOfBCs,BoundaryAreas(i)
       END DO
     END IF

     DO i=1, CurrentModel % NumberOfBcs
       BC => CurrentModel % BCs(i) % Values
       IF (.NOT. ASSOCIATED(BC) ) CALL Fatal('ComputeCoilBoundaryAreas', 'Boundary not found!')
       BCid = GetInteger(BC, 'Boundary Id', Found)
       CALL ListAddConstReal(BC, 'Area', BoundaryAreas(BCid))
     END DO

     DO i=1, CurrentModel % NumberOfBodies
       BC => CurrentModel % Bodies(i) % Values
       ChildBCs => ListGetIntegerArray( BC,'Extruded Child BCs',Found )
       IF(Found) THEN
         !PRINT *,'Child BCs area:',i,BoundaryAreas(ChildBCs)
         area = SUM(BoundaryAreas(ChildBCs)) / SIZE( ChildBCs )
         CALL ListAddConstReal(BC,'Extruded Child Area', area )
       END IF
     END DO

!-------------------------------------------------------------------
 END SUBROUTINE SetBoundaryAreasToValueLists
!-------------------------------------------------------------------


!------------------------------------------------------------------------------
  SUBROUTINE ReadComponents(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId, CompInd
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(Valuelist_t), POINTER :: CompParams
    LOGICAL :: Found
    INTEGER :: ExtMaster

    CALL Info('ReadComponents','Reading component: '//I2S(Cid),Level=20)

    Circuit => CurrentModel % CircuitModel % Circuits(CId)

    Circuit % CvarDofs = 0
    DO CompInd=1,Circuit % n_comp
      Comp => Circuit % Components(CompInd)
      Comp % nofcnts = 0
!        Comp % ComponentId = Circuits(p) % body(CompInd)
      Comp % BodyIds => GetComponentBodyIds(Comp % ComponentId)

      IF (.NOT. ASSOCIATED(Comp % ivar) ) THEN
        CALL FATAL('Circuits_Init', 'Current Circuit Variable is not found for Component '//i2s(Comp % ComponentId))
      ELSE IF (.NOT. ASSOCIATED(Comp % vvar) ) THEN
        CALL FATAL('Circuits_Init', 'Voltage Circuit Variable is not found for Component '//i2s(Comp % ComponentId))
      END IF

      CompParams => CurrentModel % Components (Comp % ComponentId) % Values
      IF (.NOT. ASSOCIATED(CompParams)) CALL Fatal ('Circuits_Init', 'Component parameters not found!')

      Comp % CoilType = GetString(CompParams, 'Coil Type', Found)
      IF (.NOT. Found) THEN
        CALL Info('Circuits_Init', 'Component '//i2s(Comp % ComponentId)//&
            ' is not a coil. Checking if it has a component type.', Level=7)
        Comp % ComponentType = GetString(CompParams, 'Component Type', Found)
        IF (.NOT. Found) CALL Fatal ('Circuits_Init', 'Component Type not found!')
      ELSE
        Comp % ComponentType = 'coil'
      END IF

      Comp % i_multiplier_re = GetConstReal(CompParams, 'Current Multiplier re', Found)
      IF (.NOT. Found) Comp % i_multiplier_re = 0._dp
      Comp % i_multiplier_im = GetConstReal(CompParams, 'Current Multiplier im', Found)
      IF (.NOT. Found) Comp % i_multiplier_im = 0._dp

      Comp % VoltageFactor = GetConstReal(CompParams, 'Circuit Equation Voltage Factor', Found)
      IF (.NOT. Found) Comp % VoltageFactor = 1._dp

      Comp % ElBoundaries => ListGetIntegerArray(CompParams, 'Electrode Boundaries', Found)

      ! This is a feature intended to make it easier to extruded meshes internally with
      ! ElmerSolver. The idea is that the code knows which are the BCs that were created
      ! from extruding this 2D body.
      ExtMaster = 0
      IF(.NOT. Found ) THEN
        IF( ListGetLogical( CurrentModel % Solver % Values,'Extruded Child BC Electrode', Found ) ) THEN

          IF( ListGetLogical( CurrentModel % Simulation,"Extruded BCs Collect",Found ) ) THEN
            CALL Fatal('Circuits_init',&
                'Conflicting keywords: "Extruded Child BC Electrode" vs. "Extruded BCs Collect"')
          END IF

          CALL Info('Circuits_init','Setting "Extruded Child BCs"',Level=10)
          BLOCK
            INTEGER :: body_id
            INTEGER, POINTER :: pIntArray(:) => NULL()
            pIntArray => ListGetIntegerArray(CompParams, 'Body', Found )
            IF(.NOT. Found) pIntArray => ListGetIntegerArray(CompParams, 'Master Bodies', Found )
            IF( Found ) THEN
              IF(SIZE(pIntArray)==1) THEN
                body_id = pIntArray(1)
                NULLIFY(pIntArray)
                pIntArray => ListGetIntegerArray(CurrentModel % Bodies(body_id) % Values,&
                    'Extruded Child BCs',Found )
                IF(Found) THEN
                  CALL Info('Circuits_init','Setting Component '//I2S(CompInd)//' "Electrode Boundaries" to '&
                      //I2S(pIntArray(1))//' '//I2S(pIntArray(2)),Level=10)
                  Comp % ElBoundaries => pIntArray
                  ExtMaster = body_id
                END IF
              END IF
            END IF
          END BLOCK
        END IF
      END IF

      ! The ends of a sheet winding's direction fields, before anything reads them.
      SELECT CASE (Comp % CoilType)
      CASE ('flat wire', 'foil sheet')
        CALL SetSheetFieldRanges(Comp % ComponentId, CompParams)
      END SELECT

      ! Must precede the coil type init, which already reads the
      ! direction field (ComputeFoilSheetSign).
      IF (ListGetLogical(CompParams, 'Coil Closed', Found)) THEN
        SELECT CASE (Comp % CoilType) 
        CASE ('foil winding', 'flat wire', 'foil sheet')
          CALL ComputeCoilCirculation(CompParams, CompInd)
        CASE ('massive')
          CALL ComputeClosedMassiveCirculation(CompParams, CompInd)
        END SELECT
      END IF

      IF (IsLumpedComponent(Comp)) THEN
       Comp % ivar % dofs = 1
        Comp % vvar % dofs = 1
        Comp % ivar % pdofs = 0
        Comp % vvar % pdofs = 0
      ELSE
        SELECT CASE (Comp % CoilType)
        CASE ('stranded')

          Comp % nofturns = GetConstReal(CompParams, 'Number of Turns', Found)
          IF (.NOT. Found) CALL Fatal('Circuits_Init','Number of Turns not found!')

          Comp % ElArea = GetConstReal(CompParams, 'Electrode Area', Found)
          IF (.NOT. Found) THEN
            CALL ComputeElectrodeArea(Comp, CompParams, ExtMaster )
            WRITE(Message,'(A,ES12.5)') 'Component '//I2S(CompInd)//' "Electrode Area" is ',Comp % ElArea
            CALL Info('Circuits_Init',Message,Level=10)
          END IF

          Comp % CoilThickness = GetConstReal(CompParams, 'Coil Thickness', Found)
          IF (.NOT. Found) Comp % CoilThickness = 1._dp

          Comp % SymmetryCoeff = GetConstReal(CompParams, 'Symmetry Coefficient', Found)
          IF (.NOT. Found) Comp % SymmetryCoeff = 1.0_dp

          Comp % N_j = Comp % CoilThickness * Comp % nofturns / Comp % ElArea

          ! Why: a closed stranded coil whose CoilSolver cuts do not cross the
          ! loop (stale 'Coil Normal') solved without a word and gave wrong R, L.
          ! Before: no check for stranded; the closed foil and massive coils are
          ! checked above, before their init, as they also normalize with what
          ! they measure. This one only checks, here as it needs N_j. Limits:
          ! only a component that carries 'Coil Closed' itself is checked, and
          ! only in 3D along the CoilSolver current (others: an Info line).
          IF (ListGetLogical(CompParams, 'Coil Closed', Found)) &
              CALL CheckClosedStrandedCurrent(Comp, CompParams)

          ! Stranded coil has current and voltage
          ! variables (which both have a dof):
          ! ------------------------------------
          Comp % ivar % dofs = 1
          Comp % vvar % dofs = 1
          Comp % ivar % pdofs = 0
          Comp % vvar % pdofs = 0

        CASE ('massive')
          ! Massive coil has current and voltage
          ! variables (which both have a dof):
          ! ------------------------------------
          Comp % ivar % dofs = 1
          Comp % vvar % dofs = 1
          Comp % ivar % pdofs = 0
          Comp % vvar % pdofs = 0

        CASE ('foil winding')
          Comp % polord = GetInteger(CompParams, 'Foil Winding Voltage Polynomial Order', Found)
          IF (.NOT. Found) Comp % polord = 2

          ! Foil winding has current and voltage
          ! variables. Current has one dof and
          ! voltage has a polynom for describing the
          ! global voltage. The polynom has 1+"polynom order"
          ! dofs. Thus voltage variable has 1+1+"polynom order"
          ! dofs (V=V0+V1*alpha+V2*alpha^2+..):
          ! dofs:
          ! V, V0, V1, V2, ...
          ! ------------------------------------
          Comp % ivar % dofs = 1
          Comp % ivar % pdofs = 0
          Comp % vvar % dofs = Comp % polord + 2
          ! polynom dofs:
          ! -------------
          Comp % vvar % pdofs = Comp % polord + 1

          Comp % coilthickness = GetConstReal(CompParams, 'Coil Thickness', Found)
          IF (.NOT. Found) CALL Fatal('Circuits_Init','Coil Thickness not found!')

          Comp % nofturns = GetConstReal(CompParams, 'Number of Turns', Found)
          IF (.NOT. Found) CALL Fatal('Circuits_Init','Number of Turns not found!')

          Comp % ElArea = GetConstReal(CompParams, 'Electrode Area', Found)
          IF (.NOT. Found) THEN
            CALL ComputeElectrodeArea(Comp, CompParams )
            WRITE(Message,'(A,ES12.5)') 'Component '//I2S(CompInd)//' "Electrode Area" is ',Comp % ElArea
            CALL Info('Circuits_Init',Message,Level=10)
          END IF

          Comp % N_j = Comp % nofturns / Comp % ElArea

        CASE ('flat wire')
          CALL InitFlatWireComponent(Comp, CompParams, CompInd, ExtMaster)

        CASE ('foil sheet')
          CALL InitFoilSheetComponent(Comp, CompParams, CompInd, ExtMaster)
        END SELECT
      END IF

      CALL AddVariableToCircuit(Circuit, Comp % ivar, CId)
      CALL AddVariableToCircuit(Circuit, Comp % vvar, CId)

    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE ReadComponents
!------------------------------------------------------------------------------

!-------------------------------------------------------------------
 SUBROUTINE ComputeElectrodeArea(Comp, CompParams, ExtMaster )
!-------------------------------------------------------------------
  USE ElementUtils
  IMPLICIT NONE
  TYPE(Component_t), POINTER :: Comp
  TYPE(ValueList_t), POINTER :: CompParams
  INTEGER, OPTIONAL :: ExtMaster

  TYPE(ValueList_t), POINTER :: BC
  TYPE(Element_t), POINTER :: Element
  TYPE(Mesh_t), POINTER :: Mesh
  INTEGER :: t, n, BCid, NoSlices
  REAL(KIND=dp) :: WFlux
  LOGICAL :: UseWvec
  CHARACTER(LEN=MAX_NAME_LEN) :: WName, Field
  LOGICAL :: Found
  LOGICAL :: Parallel

  Mesh => CurrentModel % Mesh
  Comp % ElArea = 0._dp

  ! The area is summed over this partition's elements, so it only needs reducing
  ! when the mesh really is split. See CircuitsPartitionedMesh().
  Parallel = CircuitsPartitionedMesh()

  IF (CoordinateSystemDimension() == 2) THEN
    DO t=1,GetNOFActive()
      Element => GetActiveElement(t)
      n  = GetElementNOFNodes()
      IF (ElAssocToComp(Element, Comp)) THEN
        Comp % ElArea = Comp % ElArea + ElementAreaNoAxisTreatment(Mesh, Element, n)
      END IF
    END DO

    IF( Parallel ) THEN
      Comp % ElArea = ParallelReduction(Comp % ElArea)
    END IF

    ! Add this to list since no need to compute this twice
    CALL ListAddConstReal(CompParams,'Electrode Area',Comp % ElArea )
  ELSE
    BCid = 0

    ! This is a special case for extruded meshes where the area is computed and stored
    ! in the master body that the extruded boundary comes from. This is treated only
    ! when the extruded master is given as a parameter.
    IF( PRESENT( ExtMaster ) ) BCid = ExtMaster
    IF( BCid > 0 ) THEN
      BC => CurrentModel % Bodies(BCid) % Values
      IF (.NOT. ASSOCIATED(BC) ) CALL Fatal('ComputeElectrodeArea', 'Master body not found!')
      Comp % ElArea = GetConstReal(BC, 'Extruded Child Area', Found )
      IF (.NOT. Found) CALL Fatal('ComputeElectrodeArea', '"Extruded Child Area" not found!')
    ELSE
      IF (.NOT. ASSOCIATED(Comp % ElBoundaries)) &
          CALL Fatal('ComputeElectrodeArea','Electrode Boundaries not found')
      BCid = Comp % ElBoundaries(1)
      IF( BCid < 1 .OR. BCid > CurrentModel % NumberOfBCs ) &
          CALL Fatal('ComputeElectrodeArea', 'BCid is beyond range: '//I2S(BCid))

      BC => CurrentModel % BCs(BCid) % Values
      IF (.NOT. ASSOCIATED(BC) ) CALL Fatal('ComputeElectrodeArea', 'Boundary not found!')
      Comp % ElArea = GetConstReal(BC, 'Area', Found)
      IF (.NOT. Found) CALL Fatal('ComputeElectrodeArea', '"Area" not found!')

      ! DEV-1624: the stranded current density is J = N I w / A. Its direction field w, the W
      ! vector or the gradient of the W potential, has the flux of the meshed body, not the area
      ! of the meshed electrode face; on a mesh coarser than the wire the two differ wire by
      ! wire, and parallel wires get unequal turns. A closed coil has no end face to measure it.
      IF (Comp % CoilType == 'stranded' .AND. .NOT. GetLogical(CompParams, 'Coil Closed', Found)) THEN
        CALL GetStrandedDirectionField(CompParams, UseWvec, WName)
        WFlux = StrandedElectrodeFlux(Comp, BCid, UseWvec, WName)
        IF (UseWvec) THEN
          Field = 'W vector "'//TRIM(WName)//'"'
        ELSE
          Field = 'W potential'
        END IF
        IF (WFlux > 0._dp .AND. WFlux >= STRANDED_FLUX_MIN_AREA_RATIO * Comp % ElArea) THEN
          WRITE(Message,'(A,ES12.5,A,ES12.5)') 'Component '//I2S(Comp % ComponentId)//' '// &
              TRIM(Field)//' flux ', WFlux, ' replaces the electrode face area ', Comp % ElArea
          CALL Info('ComputeElectrodeArea', Message, Level=8)
          Comp % ElArea = WFlux
        ELSE
          WRITE(Message,'(A,ES12.5,A,ES12.5,A)') 'Component '//I2S(Comp % ComponentId)//' '// &
              TRIM(Field)//' flux ', WFlux, ' is far below the electrode face area ', Comp % ElArea, &
              ', which stays'
          CALL Warn('ComputeElectrodeArea', Message)
        END IF
      END IF
    END IF
  END IF

!-------------------------------------------------------------------
 END SUBROUTINE ComputeElectrodeArea
!-------------------------------------------------------------------

!-------------------------------------------------------------------
!> DEV-1624: the direction field Add_stranded (CircuitsAndDynamics) gives a 3D stranded
!> component, by the same rule, which the two must keep. UseWvec: the component's 'Coil Use
!> W Vector', else the circuit solver's, else whether a W vector is named. WName: the W vector
!> of all stranded components, the first a stranded component names, else the solver's.
!-------------------------------------------------------------------
 SUBROUTINE GetStrandedDirectionField(CompParams, UseWvec, WName)
!-------------------------------------------------------------------
  IMPLICIT NONE
  TYPE(ValueList_t), POINTER :: CompParams
  LOGICAL :: UseWvec
  CHARACTER(LEN=MAX_NAME_LEN) :: WName

  TYPE(ValueList_t), POINTER :: SolverParams
  CHARACTER(LEN=MAX_NAME_LEN) :: CoilType
  LOGICAL :: Found, Found2, UseWvec0
  INTEGER :: i

  SolverParams => CurrentModel % Solver % Values
  UseWvec0 = GetLogical(SolverParams, 'Coil Use W Vector', Found2)
  Found = .FALSE.
  DO i = 1, CurrentModel % NumberOfComponents
    CoilType = ListGetString(CurrentModel % Components(i) % Values, 'Coil Type', Found)
    IF (.NOT. Found) CYCLE
    IF (CoilType == 'stranded') THEN
      WName = GetString(CurrentModel % Components(i) % Values, 'W Vector Variable Name', Found)
      IF (Found) EXIT
    END IF
  END DO
  IF (.NOT. Found) THEN
    WName = GetString(SolverParams, 'W Vector Variable Name', Found)
    IF (.NOT. Found) THEN
      IF (GetLogical(SolverParams, 'Use Nodal CoilCurrent', Found)) WName = 'CoilCurrent'
    END IF
    IF (.NOT. Found) THEN
      IF (GetLogical(SolverParams, 'Use Elemental CoilCurrent', Found)) WName = 'CoilCurrent e'
    END IF
    IF (.NOT. Found2) UseWvec0 = Found
  END IF
  IF (.NOT. Found) WName = 'W Vector E'

  UseWvec = GetLogical(CompParams, 'Coil Use W Vector', Found)
  IF (.NOT. Found) UseWvec = UseWvec0
!-------------------------------------------------------------------
 END SUBROUTINE GetStrandedDirectionField
!-------------------------------------------------------------------

!-------------------------------------------------------------------
!> DEV-1624: flux of a stranded coil's direction field through its electrode BCid, read as
!> Add_stranded reads it: the W vector WName, or minus the gradient of the W potential. The
!> flux is the same through every section of the meshed body: CoilSolver removes the
!> divergence of the W vector ('Fix Input Current Density'), and the W potential solves a
!> Laplace equation. Discrete form: int_V w . grad(s) dV with s = 1 on the electrode nodes
!> and 0 elsewhere. Returns 0 when the field does not exist.
!-------------------------------------------------------------------
 FUNCTION StrandedElectrodeFlux(Comp, BCid, UseWvec, WName) RESULT(Flux)
!-------------------------------------------------------------------
  USE CircuitUtils
  IMPLICIT NONE
  TYPE(Component_t), POINTER :: Comp
  INTEGER :: BCid
  LOGICAL :: UseWvec
  CHARACTER(LEN=*) :: WName
  REAL(KIND=dp) :: Flux

  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(Element_t), POINTER :: Element
  TYPE(Variable_t), POINTER :: Wpot
  TYPE(VariableHandle_t) :: Wvec_h
  TYPE(ValueList_t), POINTER :: BC
  TYPE(Nodes_t), SAVE :: Nodes
  TYPE(GaussIntegrationPoints_t) :: IP
  REAL(KIND=dp), ALLOCATABLE :: OnElectrode(:), Basis(:), dBasisdx(:,:), Wbase(:), s(:)
  REAL(KIND=dp) :: detJ, w(3), GradS(3)
  INTEGER :: k, t, n, nmax
  LOGICAL :: Found, Stat, Parallel

  Flux = 0._dp
  Mesh => CurrentModel % Mesh
  Parallel = ( ParEnv % PEs > 1 ) .AND. ( .NOT. Mesh % SingleMesh )

  IF (UseWvec) THEN
    CALL ListInitElementVariable(Wvec_h, WName, Found = Found)
  ELSE
    CALL GetWPotentialVar(Wpot)
    Found = ASSOCIATED(Wpot)
  END IF
  ! All partitions return together, or the parallel sums below would wait for the others.
  IF (Parallel) Found = ParallelReduction(MERGE(1._dp, 0._dp, Found), 1) > 0.5_dp
  IF (.NOT. Found) RETURN

  ALLOCATE(OnElectrode(Mesh % NumberOfNodes))
  OnElectrode = 0._dp
  DO t = Mesh % NumberOfBulkElements + 1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
    Element => Mesh % Elements(t)
    BC => GetBC(Element)
    IF (.NOT. ASSOCIATED(BC)) CYCLE
    IF (GetInteger(BC, 'Boundary Id', Found) /= BCid) CYCLE
    n = Element % TYPE % NumberOfNodes
    OnElectrode(Element % NodeIndexes(1:n)) = 1._dp
  END DO
  ! A bulk element may touch the electrode only through nodes it shares with another partition.
  IF (Parallel) CALL SpreadNodeMarks(Mesh, OnElectrode)

  nmax = Mesh % MaxElementDOFs
  ALLOCATE(Basis(nmax), dBasisdx(nmax,3), Wbase(nmax), s(nmax))
  DO t = 1, Mesh % NumberOfBulkElements
    Element => Mesh % Elements(t)
    ! A halo copy of an element of another partition is summed there, as the assembly does.
    IF (Parallel) THEN
      IF (Element % PartIndex /= ParEnv % MyPE) CYCLE
    END IF
    IF (.NOT. ElAssocToComp(Element, Comp)) CYCLE
    n = Element % TYPE % NumberOfNodes
    s(1:n) = OnElectrode(Element % NodeIndexes(1:n))
    IF (ALL(s(1:n) == 0._dp)) CYCLE
    IF (.NOT. UseWvec) CALL GetLocalSolution(Wbase, UElement = Element, UVariable = Wpot, Found = Found)
    CALL GetElementNodes(Nodes, UElement = Element)
    IP = GaussPoints(Element)
    DO k = 1, IP % n
      Stat = ElementInfo(Element, Nodes, IP % U(k), IP % V(k), IP % W(k), detJ, Basis, dBasisdx)
      IF (UseWvec) THEN
        w = ListGetElementVectorSolution(Wvec_h, Basis, Element, dofs = 3)
      ELSE
        w = -MATMUL(Wbase(1:n), dBasisdx(1:n,1:3))
      END IF
      GradS = MATMUL(s(1:n), dBasisdx(1:n,1:3))
      Flux = Flux + IP % s(k) * detJ * SUM(w * GradS)
    END DO
  END DO

  IF (Parallel) Flux = ParallelReduction(Flux)
  Flux = ABS(Flux)
!-------------------------------------------------------------------
 END FUNCTION StrandedElectrodeFlux
!-------------------------------------------------------------------

! This function is originally from ElementUtils. However, there is
! some kind of treatment regarding axisymmetric cases which fails
! here since we don't want that.
!------------------------------------------------------------------------------
   FUNCTION ElementAreaNoAxisTreatment( Mesh,Element,N ) RESULT(A)
!------------------------------------------------------------------------------
     TYPE(Mesh_t), TARGET :: Mesh
     INTEGER :: N
     TYPE(Element_t) :: Element
!------------------------------------------------------------------------------

     REAL(KIND=dp), TARGET :: NX(N),NY(N),NZ(N)

     REAL(KIND=dp) :: A

     TYPE(GaussIntegrationPoints_t), TARGET :: IntegStuff
     INTEGER :: N_Integ,t

     REAL(KIND=dp) :: Metric(3,3),Symb(3,3,3),dSymb(3,3,3,3), &
              SqrtMetric,SqrtElementMetric

     TYPE(Nodes_t) :: Nodes

     LOGICAL :: stat

     REAL(KIND=dp) :: Basis(n),u,v,w,x,y,z
     REAL(KIND=dp) :: dBasisdx(n,3)

     REAL(KIND=dp), DIMENSION(:), POINTER :: U_Integ,V_Integ,W_Integ,S_Integ
!------------------------------------------------------------------------------

     Nodes % x => NX
     Nodes % y => NY
     Nodes % z => NZ

     Nodes % x = Mesh % Nodes % x(Element % NodeIndexes)
     Nodes % y = Mesh % Nodes % y(Element % NodeIndexes)
     Nodes % z = Mesh % Nodes % z(Element % NodeIndexes)

     IntegStuff = GaussPoints( element )
     U_Integ => IntegStuff % u
     V_Integ => IntegStuff % v
     W_Integ => IntegStuff % w
     S_Integ => IntegStuff % s
     N_Integ  = IntegStuff % n
!
!------------------------------------------------------------------------------
!   Now we start integrating
!------------------------------------------------------------------------------
!
       A = 0.0
       DO t=1,N_Integ
!
!        Integration stuff
!
         u = U_Integ(t)
         v = V_Integ(t)
         w = W_Integ(t)
!
!------------------------------------------------------------------------------
!        Basis function values & derivatives at the integration point
!------------------------------------------------------------------------------
         stat = ElementInfo( Element,Nodes,u,v,w,SqrtElementMetric, &
                    Basis,dBasisdx )
!------------------------------------------------------------------------------
!        Coordinatesystem dependent info
!------------------------------------------------------------------------------
           A =  A + SqrtElementMetric * S_Integ(t)
       END DO
!------------------------------------------------------------------------------
   END FUNCTION ElementAreaNoAxisTreatment
!------------------------------------------------------------------------------



!------------------------------------------------------------------------------
  SUBROUTINE AddVariableToCircuit(Circuit, Variable, k)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t) :: Circuit
    TYPE(CircuitVariable_t) :: Variable
    INTEGER :: k                        ! index of the circuit, i.e. CId
    INTEGER, POINTER :: circuit_tot_n => Null()

    CALL Info('AddVariableToCircuit','Adding variables count to circuit!',Level=20)

    Circuit_tot_n => CurrentModel % CircuitModel % Circuit_tot_n

    ! Pick the partition owning this circuit variable. The circuit dofs are global
    ! in the sense that every partition may assemble into them; the owner only
    ! tells which partition holds the row of the constraint matrix. It ends up in
    ! CM % RowOwner and as the first entry of the row's neighbour list, both set
    ! in SetCircuitsParallelInfo().
    !
    ! The choice is static on purpose: all variables of the first circuit go to
    ! partition 0 and those of any further circuit to the last partition. There
    ! used to be a round-robin scheme here that stepped a saved owner counter
    ! downwards from ParEnv % PEs/2 (circuit 1) or ParEnv % PEs (other circuits)
    ! over successive calls, but its result was immediately overwritten by the
    ! constant assignment that followed it, so it never had any effect. It is
    ! removed rather than revived: a distribution worth having should follow the
    ! partitions that actually carry the coil elements of the component - the
    ! element counts already gathered in SetCircuitsParallelInfo() - and not a
    ! counter over the order in which the variables happen to be read.
    ! --------------------------------------------------------------------------
    IF(k==1) THEN
      Variable % Owner = 0
    ELSE
      Variable % Owner = ParEnv % PEs-1
    END IF

    IF (Circuit % Harmonic) THEN
      IF (Circuit % UsePerm) THEN
        Variable % valueId = Circuit % Perm(Circuit_tot_n + 1)
        Variable % ImValueId = Variable % valueId + 1
      ELSE
        Variable % valueId = Circuit_tot_n + 1
        Variable % ImValueId = Circuit_tot_n + 2
      END IF

      Circuit_tot_n = Circuit_tot_n + 2*Variable % dofs
    ELSE
      IF (Circuit % UsePerm) THEN
        Variable % valueId = Circuit % Perm(Circuit_tot_n + 1)
      ELSE
        Variable % valueId = Circuit_tot_n + 1
      END IF

      Circuit_tot_n = Circuit_tot_n + Variable % dofs
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE AddVariableToCircuit
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE AddComponentValuesToLists(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(Valuelist_t), POINTER :: CompParams
    INTEGER :: CId, CompInd

    Circuit => CurrentModel % CircuitModel % Circuits(CId)

    CALL Info('AddComponentValuesToLists','Adding "Circuit Voltage Variable *" keywords for '&
        //I2S(Circuit % n_comp)//' components in Circuit '//I2S(CId),Level=20)

    DO CompInd=1,Circuit % n_comp

      Comp => Circuit % Components(CompInd)

      CompParams => CurrentModel % Components (Comp % ComponentId) % Values
      IF (.NOT. ASSOCIATED(CompParams)) CALL Fatal ('Circuits_Init', 'Component Parameters not found!')

      CALL listAddInteger(CompParams, 'Circuit Voltage Variable Id', Comp % vvar % valueId)
      CALL listAddInteger(CompParams, 'Circuit Voltage Variable dofs', Comp % vvar % dofs)
      CALL listAddInteger(CompParams, 'Circuit Current Variable Id', Comp % ivar % valueId)
      CALL listAddInteger(CompParams, 'Circuit Current Variable dofs', Comp % ivar % dofs)

      ! N_j is only computed for the coil types that have a current density
      ! shape function, i.e. 'stranded' and 'foil winding'. It used to be
      ! published for every component, which handed MagnetoDynamics2D and
      ! CalcFields - both of which read it and abort if it is missing - an
      ! uninitialized value for 'massive' coils and for resistors.
      SELECT CASE( Comp % CoilType )
      CASE( 'stranded', 'foil winding' )
        CALL listAddConstReal(CompParams, 'Stranded Coil N_j', Comp % N_j)
      END SELECT

      CurrentModel % Components (Comp % ComponentId) % Values => CompParams
    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE AddComponentValuesToLists
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE AddBareCircuitVariables(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(CircuitVariable_t), POINTER :: CVar
    INTEGER :: CId, i

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    ! add variables that are not associated to components
    DO i=1,Circuit % n
      Cvar => Circuit % CircuitVariables(i)
      IF (Cvar % isIvar .OR. Cvar % isVvar) CYCLE
      CALL AddVariableToCircuit(Circuit, Circuit % CircuitVariables(i), CId)
    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE AddBareCircuitVariables
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE ReadCoefficientMatrices(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId,n
    TYPE(Circuit_t), POINTER :: Circuit

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    n = Circuit % n

    ! Read in the coefficient matrices for the circuit equations:
    ! Ax' + Bx = source:
    ! ------------------------------------------------------------

    CALL matc_get_array(TRIM(CktSym(CId,'A'))//CHAR(0),Circuit % A,n,n)
    CALL matc_get_array(TRIM(CktSym(CId,'B'))//CHAR(0),Circuit % B,n,n)

    IF (Circuit % Harmonic) THEN
      ! Complex multiplier matrix is used for:
      ! B = times(M,B), where B times is the element-wise product
      ! ---------------------------------------------------------
      CALL matc_get_array(TRIM(CktSym(CId,'Mre'))//CHAR(0),Circuit % Mre,n,n)
      CALL matc_get_array(TRIM(CktSym(CId,'Mim'))//CHAR(0),Circuit % Mim,n,n)
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE ReadCoefficientMatrices
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE ReadPermutationVector(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId,n,slen,i
    TYPE(Circuit_t), POINTER :: Circuit

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    n = Circuit % n

    DO i=1,n
      Circuit % Perm(i) = NINT(GetMatcReal(TRIM(CktSym(CId,'perm('//i2s(i-1)//')'))))
    END DO
    IF(ANY(Circuit % Perm /= 0)) THEN
      Circuit % UsePerm = .TRUE.
      CALL Info( 'ReadPermutationVector','Found Permutation vector for circuit '//i2s(CId), Level=4 )
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE ReadPermutationVector
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE ReadCircuitSources(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId,n,slen,i
    TYPE(Circuit_t), POINTER :: Circuit
    CHARACTER(:), ALLOCATABLE :: cmd
    CHARACTER(LEN=MAX_NAME_LEN) :: name

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    n = Circuit % n
    DO i=1,n
      ! Names of the source functions, these functions should be found
      ! in the "Body Force 1" block of the .sif file.
      ! (nc: is for 'no check' e.g. don't abort if the MATC variable is not found!)
      ! ---------------------------------------------------------------------------
      ! The 'nc:' flag stays in front of the namespace, it is read by Matc().
      slen = Matc('nc:'//TRIM(CktSym(CId,'source.'//i2s(i))),name)
      Circuit % Source(i) = name(1:slen)
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE ReadCircuitSources
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
!> Give every circuit variable its own row of the circuit coefficient matrices.
!>
!> Note that this is duplicated state, deliberately left in place. Cvar % A, B,
!> Mre and Mim are copies of row i of Circuit % A, B, Mre and Mim, so the same
!> numbers live in two places - 4n^2 doubles of them - and anything that changes
!> one has to change the other. The assembly (AddBasicCircuitEquations and the
!> Count/CreateBasicCircuitEquations pair) could index Circuit % A(i,j) directly
!> and these per-variable vectors could go away entirely; that was measured
!> against the risk and judged to be churn, since even a 200 variable circuit is
!> only a couple of megabytes and the copies are written exactly once, here.
!>
!> SourceRe and SourceIm are looser still: they are allocated with n entries per
!> variable, but only entry i of variable i is ever read or written - see the
!> source handling in AddBasicCircuitEquations - so that is n^2 storage holding n
!> values. Worth collapsing to a scalar per variable if this is ever revisited.
!------------------------------------------------------------------------------
  SUBROUTINE WriteCoeffVectorsForCircVariables(CId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: CId,n,i
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(CircuitVariable_t), POINTER :: Cvar

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    n = Circuit % n

    DO i=1,n
      Cvar => Circuit % CircuitVariables(i)

      ALLOCATE(Cvar % A(Circuit % n), &
               Cvar % B(Circuit % n), &
               Cvar % Mre(Circuit % n), &
               Cvar % Mim(Circuit % n), &
               Cvar % SourceRe(Circuit % n), &
               Cvar % SourceIm(Circuit % n))
      Cvar % A = 0._dp
      Cvar % B = 0._dp
      Cvar % Mre = 0._dp
      Cvar % Mim = 0._dp
      Cvar % SourceRe = 0._dp
      Cvar % SourceIm = 0._dp

      ! Plain copies. The tests for a nonzero source value that used to guard
      ! these were redundant, the targets having been zeroed just above.
      Cvar % A(1:n) = Circuit % A(i,1:n)
      Cvar % B(1:n) = Circuit % B(i,1:n)
      Cvar % Mre(1:n) = Circuit % Mre(i,1:n)
      Cvar % Mim(1:n) = Circuit % Mim(i,1:n)
    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE WriteCoeffVectorsForCircVariables
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Terminal coupling of massive coils: their two terminal faces are equipotentials of
!> the circuit. It is on for open massive coils of the 3D harmonic A-V solver with
!> 'Electrodynamics Model', and 'Terminal Coupling' of the component switches it on
!> or off in any other case. The faces are the boundary conditions with W = 1 (plus)
!> and W = 0 (minus) that belong to the coil, 'Electrode Boundaries(2) = plus minus'
!> (boundary condition numbers) overrides them. The nodes are the node potentials
!> u_* of the voltage equation of the coil, v_component = u_plus - u_minus, the names
!> 'Positive Node' and 'Negative Node' override them; a missing one is ground. Without
!> such an equation the coil voltage drives the plus face and the minus face is
!> grounded. What is not clear is an error, never a guess.
!> The current into the plus face is i_component;
!> the current into the minus face differs from -i_component by the displacement
!> current, which enters the current balance row of the minus node. That row is the
!> one with a negative coefficient of i_component: the balance rows count currents
!> that leave a node as positive. The field solver stamps the coupling
!> (StampTerminalCouplings in WhitneyAVHarmonicSolver).
!------------------------------------------------------------------------------
  SUBROUTINE InitTerminalCouplings(CId)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    INTEGER :: CId

    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(Solver_t), POINTER :: ASolver
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER, POINTER :: Electrodes(:)
    CHARACTER(:), ALLOCATABLE :: PlusName, MinusName, Who
    INTEGER :: CompInd, jv, ji, jp, jm, rMinus, nMinus
    LOGICAL :: Found, HasPlus, HasMinus, MinusGround, Active, Named
    LOGICAL, ALLOCATABLE :: IsNode(:)
    INTEGER, ALLOCATABLE :: WKind(:), Hits(:,:)
    INTEGER :: k, Faces(2)
    CHARACTER(*), PARAMETER :: Caller = 'InitTerminalCouplings'

    Circuit => CurrentModel % CircuitModel % Circuits(CId)
    ASolver => CurrentModel % CircuitModel % ASolver
    ALLOCATE(IsNode(Circuit % n))
    DO k = 1, Circuit % n
      IsNode(k) = LowerCase(Circuit % names(k)(1:2)) == 'u_'
    END DO
    DO CompInd = 1, Circuit % n_comp
      Comp => Circuit % Components(CompInd)
      CompParams => CurrentModel % Components(Comp % ComponentId) % Values
      Who = 'Component '//I2S(Comp % ComponentId)//': '
      Active = WantsTerminals()
      CALL ListAddLogical(CompParams, 'Terminal Coupling Active', Active)
      IF (ALLOCATED(Comp % PlusDofs)) DEALLOCATE(Comp % PlusDofs)
      IF (ALLOCATED(Comp % MinusDofs)) DEALLOCATE(Comp % MinusDofs)
      IF (.NOT. Active) CYCLE
      IF (Comp % ComponentType == 'resistor' .OR. Comp % CoilType /= 'massive') CALL Fatal(Caller, &
          Who//'"Terminal Coupling" needs a massive coil')
      IF (CoordinateSystemDimension() /= 3 .OR. ASolver % Variable % DOFs /= 2) CALL Fatal(Caller, &
          Who//'"Terminal Coupling" needs the 3D harmonic A-V solver')
      IF (ListGetLogical(CompParams, 'Coil Closed', Found) .OR. &
          ListGetLogical(CompParams, 'London Equations', Found)) CALL Fatal(Caller, &
          Who//'"Terminal Coupling" does not support closed or London coils')
      IF ((Comp % i_multiplier_re /= 0._dp .AND. Comp % i_multiplier_re /= 1._dp) .OR. &
          Comp % i_multiplier_im /= 0._dp) CALL Fatal(Caller, &
          Who//'"Terminal Coupling" does not support a current multiplier')

      ! As read with the component: the given pair, or the ends of an extruded coil.
      Electrodes => Comp % ElBoundaries
      Found = ASSOCIATED(Electrodes)
      IF (Found) THEN
        IF (SIZE(Electrodes) /= 2) CALL Fatal(Caller, Who//'"Electrode Boundaries" must be two boundary conditions')
        IF (ANY(Electrodes < 1 .OR. Electrodes > CurrentModel % NumberOfBCs)) CALL Fatal(Caller, &
            Who//'"Electrode Boundaries" names a boundary condition that does not exist')
        Faces = Electrodes
      ELSE
        IF (.NOT. ALLOCATED(Hits)) CALL MatchTerminalFaces(WKind, Hits)
        Faces(1) = OwnFace(1, 'plus terminal (W = 1)')
        Faces(2) = OwnFace(0, 'minus terminal (W = 0)')
      END IF
      CALL GetTerminalDofs(Faces(1), Comp % PlusDofs)
      CALL GetTerminalDofs(Faces(2), Comp % MinusDofs)

      PlusName = ListGetString(CompParams, 'Positive Node', HasPlus)
      MinusName = ListGetString(CompParams, 'Negative Node', HasMinus)

      jv = VariableIndex(Comp % vvar)
      ji = VariableIndex(Comp % ivar)
      rMinus = MinusBalanceRow(jv, ji, nMinus)
      IF (nMinus > 1) CALL Fatal(Caller, Who//'several current balance rows take its minus terminal current')

      Comp % PlusVar => Comp % vvar
      Comp % MinusVar => Null()
      Comp % MinusKcl => Null()
      jp = 0
      jm = 0
      Named = HasPlus .OR. HasMinus
      IF (Named) THEN
        ! One of the two names: the equations give the other.
        IF (.NOT. (HasPlus .AND. HasMinus)) Found = FindNodes(jv, jp, jm)
        IF (HasPlus) jp = NodeIndex(PlusName, HasPlus, Who//'Positive Node')
        IF (HasMinus) jm = NodeIndex(MinusName, HasMinus, Who//'Negative Node')
        IF (.NOT. KvlMatches(jv, jp, jm)) CALL Fatal(Caller, &
            Who//'no circuit equation says v_component = Positive Node - Negative Node')
      ELSE
        Named = FindNodes(jv, jp, jm)
        ! A coil from a node to ground with a voltage factor takes its own voltage.
        IF (Named .AND. jm == 0 .AND. Comp % VoltageFactor /= 1._dp) Named = .FALSE.
      END IF
      IF (Named) THEN
        IF (Comp % VoltageFactor /= 1._dp) CALL Fatal(Caller, &
            Who//'the nodes of the circuit need "Circuit Equation Voltage Factor" = 1')
        Comp % PlusVar => Null()
        IF (jp > 0) Comp % PlusVar => Circuit % CircuitVariables(jp)
        IF (jm > 0) Comp % MinusVar => Circuit % CircuitVariables(jm)
      END IF
      MinusGround = .NOT. ASSOCIATED(Comp % MinusVar)
      IF (MinusGround .AND. nMinus > 0) CALL Fatal(Caller, Who// &
          'its minus terminal is at circuit ground but a current balance row takes its current')
      IF (.NOT. MinusGround .AND. nMinus == 0) CALL Fatal(Caller, &
          Who//'no current balance row takes the current of its Negative Node')
      IF (.NOT. MinusGround) THEN
        IF (ANY(Circuit % Mre(rMinus,:) /= 0._dp .OR. Circuit % Mim(rMinus,:) /= 0._dp)) CALL Fatal(Caller, &
            Who//'the current balance row of its Negative Node has complex multipliers (Mre, Mim)')
        IF (.NOT. RowOfNode(rMinus, jm)) CALL Fatal(Caller, Who//'the balance row with a negative coefficient '// &
            'of its current is not that of its Negative Node: the rows must count currents that leave a node as positive')
        Comp % MinusKcl => Circuit % CircuitVariables(rMinus)
        Comp % MinusKclCoeff = Circuit % B(rMinus, ji)
      END IF
      CALL Info(Caller, Who//'terminals coupled to the circuit: boundary conditions '//I2S(Faces(1))//' (plus) and '// &
          I2S(Faces(2))//' (minus), nodes '//NodeName(Comp % PlusVar)//' and '//NodeName(Comp % MinusVar), Level=4)
    END DO
    CALL ShuntFloatingNodes()

  CONTAINS

    ! Is this coil coupled through its terminals?
    FUNCTION WantsTerminals() RESULT(Wants)
      LOGICAL :: Wants
      LOGICAL :: Given, Suits

      Wants = ListGetLogical(CompParams, 'Terminal Coupling', Given)
      IF (Given) RETURN
      IF (.NOT. Circuit % Harmonic .OR. Comp % ComponentType == 'resistor') RETURN
      IF (CoordinateSystemDimension() /= 3 .OR. ASolver % Variable % DOFs /= 2) RETURN
      IF (.NOT. ListGetLogical(ASolver % Values, 'Electrodynamics Model', Given)) RETURN
      Suits = Comp % CoilType == 'massive'
      IF (ListGetLogical(CompParams, 'Coil Closed', Given)) Suits = .FALSE.
      IF (ListGetLogical(CompParams, 'London Equations', Given)) Suits = .FALSE.
      Wants = Suits
      IF (.NOT. Suits) CALL Warn(Caller, Who//'this coil is not coupled to the circuit at its terminals, '// &
          'its capacitance is missing')
    END FUNCTION WantsTerminals

    ! The one boundary condition of this kind (1: W = 1, 0: W = 0) that belongs to the coil.
    FUNCTION OwnFace(Kind, What) RESULT(b)
      INTEGER :: Kind, b, i, c, cnt
      CHARACTER(LEN=*) :: What
      b = 0
      cnt = 0
      DO i = 1, CurrentModel % NumberOfBCs
        IF (WKind(i) /= Kind .OR. Hits(Comp % ComponentId, i) == 0) CYCLE
        cnt = cnt + 1
        b = i
        DO c = 1, CurrentModel % NumberOfComponents
          IF (c /= Comp % ComponentId .AND. Hits(c, i) > 0) CALL Fatal(Caller, Who//'boundary condition '// &
              I2S(i)//' is a terminal of component '//I2S(c)//' as well')
        END DO
      END DO
      IF (cnt == 0) CALL Fatal(Caller, Who//'no boundary condition is its '//What//', '// &
          'which the displacement current needs: set "Electrode Boundaries"')
      IF (cnt > 1) CALL Fatal(Caller, Who//'several boundary conditions are its '//What)
    END FUNCTION OwnFace

    FUNCTION NodeName(Pot) RESULT(str)
      TYPE(CircuitVariable_t), POINTER :: Pot
      CHARACTER(:), ALLOCATABLE :: str
      str = 'ground'
      IF (ASSOCIATED(Pot)) str = TRIM(Circuit % names(VariableIndex(Pot)))
    END FUNCTION NodeName

    ! Node potentials of the coil voltage, from the source-free equation that has no other
    ! variables than the coil voltage and node potentials.
    FUNCTION FindNodes(jv, jp, jm) RESULT(Ok)
      INTEGER :: jv, jp, jm, i, j, p1, m1, nRows
      LOGICAL :: Ok, Fits
      nRows = 0
      DO i = 1, Circuit % n
        IF (Circuit % B(i,jv) == 0._dp) CYCLE
        IF (ANY(Circuit % A(i,:) /= 0._dp)) CYCLE
        IF (ANY(Circuit % Mre(i,:) /= 0._dp .OR. Circuit % Mim(i,:) /= 0._dp)) CYCLE
        IF (LEN_TRIM(Circuit % Source(i)) > 0) CYCLE
        Fits = .TRUE.
        p1 = 0
        m1 = 0
        DO j = 1, Circuit % n
          IF (j == jv .OR. Circuit % B(i,j) == 0._dp) CYCLE
          IF (.NOT. IsNode(j)) THEN
            Fits = .FALSE.
          ELSE IF (Circuit % B(i,j) == -Circuit % B(i,jv) .AND. p1 == 0) THEN
            p1 = j
          ELSE IF (Circuit % B(i,j) == Circuit % B(i,jv) .AND. m1 == 0) THEN
            m1 = j
          ELSE
            Fits = .FALSE.
          END IF
        END DO
        IF (.NOT. Fits) CYCLE
        nRows = nRows + 1
        IF (nRows > 1 .AND. (p1 /= jp .OR. m1 /= jm)) CALL Fatal(Caller, &
            Who//'two voltage equations give it different circuit nodes')
        jp = p1
        jm = m1
      END DO
      Ok = nRows > 0
    END FUNCTION FindNodes

    ! Without displacement current nothing ties a circuit without a path to ground to the
    ! field, so its potential is free. One node of each such part of the circuit gets a small
    ! conductance to ground, too small to carry a current that matters, as the part may
    ! still be grounded in the field. CheckShunts finds the currents that only it could carry.
    SUBROUTINE ShuntFloatingNodes()
      INTEGER :: Group(Circuit % n), Nodes(Circuit % n), i, j, k, m, g
      LOGICAL :: Given, Driven(Circuit % n), Harmonic

      ! Only a harmonic run: without a frequency GetAngularFrequency reads the active
      ! elements of the circuit solver, which has none.
      Harmonic = .FALSE.
      IF (Circuit % Harmonic) Harmonic = GetAngularFrequency() > 0._dp
      IF (Harmonic) THEN
        IF (ListGetLogical(ASolver % Values, 'Electrodynamics Model', Given)) RETURN
        IF (ListGetLogical(ASolver % Values, 'Darwin Model', Given)) RETURN
      END IF

      ! Group(i) > 0 for node potentials; group 0 has a path to ground.
      Group = -1
      DO i = 1, Circuit % n
        IF (LowerCase(Circuit % names(i)(1:2)) == 'u_') Group(i) = i
        DO j = 1, Circuit % n_comp
          IF (ASSOCIATED(Circuit % Components(j) % PlusVar, Circuit % CircuitVariables(i)) .AND. &
              .NOT. Circuit % CircuitVariables(i) % isVvar) Group(i) = i
          IF (ASSOCIATED(Circuit % Components(j) % MinusVar, Circuit % CircuitVariables(i))) Group(i) = i
        END DO
      END DO
      ! Voltages of the branches whose current is given: they neither ground nor link nodes.
      Driven = .FALSE.
      DO i = 1, Circuit % n
        IF (LEN_TRIM(Circuit % Source(i)) == 0) CYCLE
        IF (COUNT(Circuit % B(i,:) /= 0._dp) /= 1 .OR. ANY(Circuit % A(i,:) /= 0._dp)) CYCLE
        j = MAXLOC(ABS(Circuit % B(i,:)), 1)
        IF (Circuit % CircuitVariables(j) % isIvar) CYCLE
        IF (LowerCase(Circuit % names(j)(1:2)) /= 'i_') CYCLE
        DO k = 1, Circuit % n
          IF (LowerCase(Circuit % names(k)(1:2)) == 'v_' .AND. &
              Circuit % names(k)(3:) == Circuit % names(j)(3:)) Driven(k) = .TRUE.
        END DO
      END DO

      ! The voltage equation of a branch links its two nodes, or grounds its one node.
      DO i = 1, Circuit % n
        Given = .FALSE.
        m = 0
        DO j = 1, Circuit % n
          IF (Circuit % B(i,j) == 0._dp) CYCLE
          IF (LowerCase(Circuit % names(j)(1:2)) == 'v_') Given = .TRUE.
          IF (Group(j) < 0) CYCLE
          m = m + 1
          Nodes(m) = j
        END DO
        IF (m == 0 .OR. .NOT. Given) CYCLE
        IF (ANY(Driven .AND. Circuit % B(i,:) /= 0._dp)) CYCLE
        g = 0
        IF (m == 2) g = MINVAL(Group(Nodes(1:2)))
        DO k = 1, m
          j = Group(Nodes(k))
          IF (j /= g) WHERE (Group == j) Group = g
        END DO
      END DO

      DO CompInd = 1, Circuit % n_comp
        Comp => Circuit % Components(CompInd)
        IF (.NOT. ASSOCIATED(Comp % MinusKcl)) CYCLE
        j = VariableIndex(Comp % MinusVar)
        g = Group(j)
        IF (g <= 0) CYCLE
        IF (.NOT. ListGetLogical(ASolver % Values, 'Export Lagrange Multiplier', Given)) CALL Fatal(Caller, &
            'A circuit without a path to ground needs "Export Lagrange Multiplier = True"')
        Comp % MinusKcl % ShuntNode => Comp % MinusVar
        WHERE (Group == g) Group = 0
        CALL Info(Caller, 'Circuit '//I2S(CId)//' has no path to ground: potentials are relative to '// &
            TRIM(Circuit % names(j)), Level=4)
      END DO
    END SUBROUTINE ShuntFloatingNodes

    SUBROUTINE GetTerminalDofs(BCid, Dofs)
      INTEGER :: BCid
      INTEGER, ALLOCATABLE :: Dofs(:)
      REAL(KIND=dp) :: cnt
      CALL GetBoundaryNodalDofs(BCid, ASolver % Mesh, ASolver % Variable % Perm, Dofs)
      cnt = SIZE(Dofs)
      IF (ParEnv % PEs > 1) cnt = ParallelReduction(cnt)
      IF (cnt <= 0._dp) CALL Fatal(Caller, Who//'no potential on boundary condition '//I2S(BCid))
    END SUBROUTINE GetTerminalDofs

    ! Index of a circuit variable in the tableau.
    FUNCTION VariableIndex(Cvar) RESULT(ind)
      TYPE(CircuitVariable_t), POINTER :: Cvar
      INTEGER :: ind
      DO ind = 1, Circuit % n
        IF (Circuit % CircuitVariables(ind) % ValueId == Cvar % ValueId) RETURN
      END DO
      CALL Fatal(Caller, Who//'circuit variable not found')
    END FUNCTION VariableIndex

    FUNCTION LowerCase(str) RESULT(low)
      CHARACTER(LEN=*) :: str
      CHARACTER(LEN=MAX_NAME_LEN) :: low
      INTEGER :: n
      low = ' '
      n = StringToLowerCase(low, str)
    END FUNCTION LowerCase

    ! Index of the named node potential; 0 is ground.
    FUNCTION NodeIndex(Name, Given, What) RESULT(ind)
      CHARACTER(LEN=*) :: Name, What
      LOGICAL :: Given
      INTEGER :: ind
      ind = 0
      IF (.NOT. Given) RETURN
      IF (LowerCase(Name) == 'ground') RETURN
      DO ind = 1, Circuit % n
        IF (LowerCase(Circuit % names(ind)) == LowerCase(Name)) RETURN
      END DO
      CALL Fatal(Caller, What//' "'//TRIM(Name)//'" is not a variable of circuit '//I2S(CId))
    END FUNCTION NodeIndex

    ! Is there an equation v = u_plus - u_minus?
    FUNCTION KvlMatches(jv, jp, jm) RESULT(Ok)
      INTEGER :: jv, jp, jm, i, j
      LOGICAL :: Ok
      Ok = .FALSE.
      DO i = 1, Circuit % n
        IF (Circuit % B(i,jv) == 0._dp) CYCLE
        IF (ANY(Circuit % A(i,:) /= 0._dp)) CYCLE
        IF (ANY(Circuit % Mre(i,:) /= 0._dp .OR. Circuit % Mim(i,:) /= 0._dp)) CYCLE
        IF (LEN_TRIM(Circuit % Source(i)) > 0) CYCLE
        Ok = .TRUE.
        DO j = 1, Circuit % n
          IF (j == jv) CYCLE
          IF (j == jp) THEN
            IF (Circuit % B(i,j) /= -Circuit % B(i,jv)) Ok = .FALSE.
          ELSE IF (j == jm) THEN
            IF (Circuit % B(i,j) /= Circuit % B(i,jv)) Ok = .FALSE.
          ELSE IF (Circuit % B(i,j) /= 0._dp) THEN
            Ok = .FALSE.
          END IF
        END DO
        IF (Ok) RETURN
      END DO
    END FUNCTION KvlMatches

    ! Can this be the balance row of the node? All its branches whose voltage equation is
    ! found by name (i_x and v_x) must end at the node.
    FUNCTION RowOfNode(row, node) RESULT(Ok)
      INTEGER :: row, node, i, j, k
      LOGICAL :: Ok
      Ok = .TRUE.
      DO j = 1, Circuit % n
        IF (Circuit % B(row,j) == 0._dp) CYCLE
        DO k = 1, Circuit % n
          IF (LowerCase(Circuit % names(k)(1:2)) /= 'v_') CYCLE
          IF (Circuit % names(k)(3:) /= Circuit % names(j)(3:)) CYCLE
          DO i = 1, Circuit % n
            IF (Circuit % B(i,k) == 0._dp .OR. LEN_TRIM(Circuit % Source(i)) > 0) CYCLE
            IF (.NOT. ANY(Circuit % B(i,:) /= 0._dp .AND. IsNode)) CYCLE
            IF (Circuit % B(i,node) == 0._dp) Ok = .FALSE.
          END DO
        END DO
      END DO
    END FUNCTION RowOfNode

    ! The current balance row of the coil's minus node: a row of currents only
    ! that takes the coil current with a negative coefficient. nRows counts them.
    FUNCTION MinusBalanceRow(jv, ji, nRows) RESULT(row)
      INTEGER :: jv, ji, nRows, row, i, j
      LOGICAL :: Balance
      row = 0
      nRows = 0
      DO i = 1, Circuit % n
        IF (i == jv .OR. Circuit % B(i,ji) >= 0._dp) CYCLE
        IF (ANY(Circuit % A(i,:) /= 0._dp)) CYCLE
        ! Alone with a source it is a current drive, alone without one an open end.
        Balance = COUNT(Circuit % B(i,:) /= 0._dp) > 1 .OR. LEN_TRIM(Circuit % Source(i)) == 0
        DO j = 1, Circuit % n
          IF (Circuit % B(i,j) == 0._dp) CYCLE
          IF (LowerCase(Circuit % names(j)(1:2)) /= 'i_') Balance = .FALSE.
        END DO
        IF (.NOT. Balance) CYCLE
        nRows = nRows + 1
        row = i
      END DO
    END FUNCTION MinusBalanceRow
!------------------------------------------------------------------------------
  END SUBROUTINE InitTerminalCouplings
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Which boundary conditions give W, 1 or 0 (WKind, -1 otherwise), and how many of
!> their faces belong to which massive component (Hits): faces of its bodies, or
!> with an impedance boundary the faces whose edges lie on it.
!------------------------------------------------------------------------------
  SUBROUTINE MatchTerminalFaces(WKind, Hits)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    INTEGER, ALLOCATABLE :: WKind(:), Hits(:,:)
    TYPE(Variable_t), POINTER :: Wpot
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Element_t), POINTER :: Element
    TYPE(ValueList_t), POINTER :: Params
    INTEGER, POINTER :: Bodies(:), BCs(:)
    REAL(KIND=dp), ALLOCATABLE :: Mark(:)
    CHARACTER(:), ALLOCATABLE :: WName
    TYPE(ValueListEntry_t), POINTER :: ptr
    REAL(KIND=dp) :: w
    INTEGER :: b, c, t, n
    LOGICAL :: Found, Own

    Mesh => CurrentModel % CircuitModel % ASolver % Mesh
    WName = 'W'
    CALL GetWPotentialVar(Wpot, Quiet=.TRUE.)
    ! WPotentialSolver writes its variable W to the field "W Potential".
    IF (ASSOCIATED(Wpot)) THEN
      WName = TRIM(Wpot % Name)
      t = INDEX(WName, ' potential', BACK=.TRUE.)
      IF (t > 1) WName = WName(1:t-1)
    END IF

    ALLOCATE(WKind(CurrentModel % NumberOfBCs), Hits(CurrentModel % NumberOfComponents, CurrentModel % NumberOfBCs))
    ALLOCATE(Mark(Mesh % NumberOfNodes))
    WKind = -1
    Hits = 0
    DO b = 1, CurrentModel % NumberOfBCs
      ptr => ListFind(CurrentModel % BCs(b) % Values, WName, Found)
      IF (.NOT. Found) CYCLE
      IF (ptr % TYPE /= LIST_TYPE_CONSTANT_SCALAR) CYCLE
      w = ListGetConstReal(CurrentModel % BCs(b) % Values, WName)
      IF (w == 1._dp) WKind(b) = 1
      IF (w == 0._dp) WKind(b) = 0
    END DO

    DO c = 1, CurrentModel % NumberOfComponents
      Params => CurrentModel % Components(c) % Values
      IF (.NOT. ASSOCIATED(Params)) CYCLE
      IF (ListGetString(Params, 'Coil Type', Found) /= 'massive') CYCLE
      Bodies => ListGetIntegerArray(Params, 'Body', Found)
      IF (.NOT. Found) Bodies => ListGetIntegerArray(Params, 'Master Bodies', Found)
      IF (.NOT. Found) Bodies => Null()
      BCs => Null()
      IF (.NOT. ASSOCIATED(Bodies)) BCs => ListGetIntegerArray(Params, 'Master BCs', Found)

      Mark = 0._dp
      IF (ASSOCIATED(BCs)) THEN
        DO t = Mesh % NumberOfBulkElements + 1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
          Element => Mesh % Elements(t)
          IF (ALL(BCs /= GetBCId(Element))) CYCLE
          n = Element % TYPE % NumberOfNodes
          Mark(Element % NodeIndexes(1:n)) = 1._dp
        END DO
        IF (ParEnv % PEs > 1 .AND. .NOT. Mesh % SingleMesh) CALL SpreadNodeMarks(Mesh, Mark)
      END IF

      DO t = Mesh % NumberOfBulkElements + 1, Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
        Element => Mesh % Elements(t)
        IF (Element % TYPE % DIMENSION /= 2) CYCLE
        b = GetBCId(Element)
        IF (b <= 0) CYCLE
        IF (WKind(b) < 0) CYCLE
        n = Element % TYPE % NumberOfNodes
        Own = .FALSE.
        IF (ASSOCIATED(Bodies)) THEN
          Own = ParentIn(Element % BoundaryInfo % Left) .OR. ParentIn(Element % BoundaryInfo % Right)
        ELSE IF (ASSOCIATED(BCs)) THEN
          Own = COUNT(Mark(Element % NodeIndexes(1:n)) > 0._dp) >= 2
        END IF
        IF (Own) Hits(c, b) = Hits(c, b) + 1
      END DO
      IF (ParEnv % PEs > 1) THEN
        DO b = 1, CurrentModel % NumberOfBCs
          Hits(c, b) = ParallelReduction(Hits(c, b))
        END DO
      END IF
    END DO

  CONTAINS

    FUNCTION ParentIn(Parent) RESULT(In)
      TYPE(Element_t), POINTER :: Parent
      LOGICAL :: In
      In = .FALSE.
      IF (ASSOCIATED(Parent)) In = ANY(Bodies == Parent % BodyId)
    END FUNCTION ParentIn
!------------------------------------------------------------------------------
  END SUBROUTINE MatchTerminalFaces
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Terminal faces that share nodes cannot have separate potentials or currents.
!------------------------------------------------------------------------------
  SUBROUTINE CheckTerminalOverlap()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    INTEGER, ALLOCATABLE :: Owner(:)
    INTEGER :: p, c

    ALLOCATE(Owner(CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows / 2))
    Owner = 0
    DO p = 1, CurrentModel % CircuitModel % n_Circuits
      DO c = 1, CurrentModel % CircuitModel % Circuits(p) % n_comp
        Comp => CurrentModel % CircuitModel % Circuits(p) % Components(c)
        IF (.NOT. ALLOCATED(Comp % PlusDofs)) CYCLE
        CALL Claim(Comp % PlusDofs)
        CALL Claim(Comp % MinusDofs)
      END DO
    END DO

  CONTAINS

    SUBROUTINE Claim(Dofs)
      INTEGER :: Dofs(:), l
      DO l = 1, SIZE(Dofs)
        IF (Owner(Dofs(l)) /= 0) CALL Fatal('CheckTerminalOverlap', &
            'Component '//I2S(Comp % ComponentId)//': a terminal face shares nodes with a terminal of component '// &
            I2S(Owner(Dofs(l)))//', leave a gap between terminals.')
      END DO
      DO l = 1, SIZE(Dofs)
        Owner(Dofs(l)) = Comp % ComponentId
      END DO
    END SUBROUTINE Claim
!------------------------------------------------------------------------------
  END SUBROUTINE CheckTerminalOverlap
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION IdInList(Id, List) RESULT (T)
!------------------------------------------------------------------------------
     IMPLICIT NONE
     INTEGER :: List(:), Id
     LOGICAL :: T
     T = .FALSE.
     IF (ANY(List == Id)) T = .TRUE.
!------------------------------------------------------------------------------
   END FUNCTION IdInList
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION ElAssocToComp(Element, Component) RESULT (T)
!------------------------------------------------------------------------------
     IMPLICIT NONE
     TYPE(Component_t), POINTER :: Component
     TYPE(Element_t), POINTER :: Element
     INTEGER :: k
     LOGICAL :: T, Found

     k = GetInteger(GetBC(Element), 'Component', Found)

     IF (Found) THEN
       T = (k .eq. Component % ComponentId)
     ELSE IF (ASSOCIATED(Component % BodyIds)) THEN
       T = IdInList(Element % BodyId, Component % BodyIds)
     ELSE
       T = .False.
     END IF

!------------------------------------------------------------------------------
   END FUNCTION ElAssocToComp
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION ElAssocToCvar(Element, Cvar) RESULT (T)
!------------------------------------------------------------------------------
     IMPLICIT NONE
     TYPE(CircuitVariable_t), POINTER :: Cvar
     TYPE(Element_t), POINTER :: Element
     LOGICAL :: T
     T = .FALSE.
     IF (ASSOCIATED(Cvar % Component)) THEN
       IF (ASSOCIATED(Cvar % Component % BodyIds)) &
       T = IdInList(Element % BodyId, Cvar % Component % BodyIds)
     END IF
!------------------------------------------------------------------------------
   END FUNCTION ElAssocToCvar
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION AddIndex(Ind, Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    Integer :: Ind, AddIndex
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (harm) THEN
      AddIndex = 2 * Ind
    ELSE
      AddIndex = Ind
    END IF
!------------------------------------------------------------------------------
  END FUNCTION AddIndex
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION AddImIndex(Ind)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Ind
    Integer :: AddImIndex
    IF ( .NOT. CurrentModel % CircuitModel % Harmonic ) CALL Fatal ('AddImIndex','Model is not of harmonic type!')

    AddImIndex = 2 * Ind + 1
!------------------------------------------------------------------------------
  END FUNCTION AddImIndex
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION ReIndex(Ind, Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Ind, ReIndex
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (harm) THEN
      ReIndex = 2 * Ind - 1
    ELSE
      ReIndex = Ind
    END IF
!------------------------------------------------------------------------------
  END FUNCTION ReIndex
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  FUNCTION ImIndex(Ind)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    Integer :: Ind, ImIndex

    ImIndex = 2 * Ind
!------------------------------------------------------------------------------
  END FUNCTION ImIndex
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION HasSupport(Element, nn) RESULT(support)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    INTEGER :: nn, dim
    TYPE(Element_t) :: Element
    LOGICAL :: support, Found, Gate=.FALSE.
    INTEGER :: MyGen = -1
    REAL(KIND=dp) :: wBase(nn)
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Variable_t), POINTER, SAVE :: Wpot => NULL()
    SAVE dim, MyGen, Gate

    IF (MyGen /= CircuitsGeneration()) THEN
      MyGen = CircuitsGeneration()
      dim = CoordinateSystemDimension()

      ! Resolve the wire direction potential through GetWPotentialVar(), which is
      ! what the assembly routines use: "W Potential" first and "W" only as a
      ! fallback. This used to ask for "W" and nothing else, so a case naming its
      ! potential "W Potential" found no support in any element and had all of its
      ! massive and foil winding elements dropped - from the matrix structure as
      ! well as from the assembly, hence without so much as a warning.
      !
      ! Only in 3D, and quietly: in 2D nothing below looks at the field, and a
      ! 2D case is not expected to have one. Asking anyway is what made every 2D
      ! circuit case warn about a missing "W".
      Wpot => NULL()
      IF( dim == 3 ) CALL GetWPotentialVar(Wpot, Quiet=.TRUE.)

      ! With no such field at all there is nothing to test against, so do not
      ! gate on it. The component may be driven by its own current density
      ! instead ("Coil Use W Vector", "Foil Winding Use J Vector"), and answering
      ! .FALSE. here would silently discard every one of its elements.
      Gate = ( dim == 3 .AND. ASSOCIATED(Wpot) )
      IF( dim == 3 .AND. .NOT. ASSOCIATED(Wpot) ) THEN
        CALL Info('HasSupport','No potential field to test element support with, '//&
            'accepting all elements of coil components',Level=7)
      END IF
    END IF

    support = .TRUE.
    IF (Gate) THEN
      ! TRAFOLO: a closed coil has no electrode potential W at all; its
      ! direction field is the CoilSolver cut potential, which is defined on
      ! every element of the coil.
      CompParams => GetComponentParams(Element)
      IF (ASSOCIATED(CompParams)) THEN
        IF (ListGetLogical(CompParams,'Coil Closed',Found)) RETURN
      END IF
      Wbase = 0.0_dp
      CALL GetLocalSolution(Wbase,UElement=Element,UVariable=Wpot)
      support = ANY( Wbase(1:nn) /= 0.0_dp )
    END IF
!------------------------------------------------------------------------------
   END FUNCTION HasSupport
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
! Create a standard variable associated to the mesh that may be use for dependencies.
!------------------------------------------------------------------------------
  SUBROUTINE Circuits_ToMeshVariable(Solver,crt)

    TYPE(Solver_t) :: Solver
    REAL(KIND=dp) :: Crt(:)

    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(CircuitVariable_t), POINTER :: CVar
    TYPE(Variable_t), POINTER :: Var, VarIm
    INTEGER :: p,i,n,nv,ni,m,iv,nsize
    TYPE(Mesh_t), POINTER :: Mesh
    LOGICAL :: Found
    CHARACTER(:), ALLOCATABLE :: CrtName,VarName,VarnameIm

    IF( .NOT. ListGetLogical( Solver % Values,'Export Circuit Variables',Found ) ) RETURN

    CALL Info('Circuit_ToMeshVariable','Adding circuit variables to be mesh variables')

    Mesh => Solver % Mesh

    DO p=1,CurrentModel % CircuitModel % n_Circuits
      CALL Info('Circuit_ToMeshVariable','Adding circuit: '//I2S(p),Level=12)

      Circuit => CurrentModel % CircuitModel % Circuits(p)

      n = Circuit % n

      IF( CurrentModel % CircuitModel % n_Circuits == 1) THEN
        crtName = 'crt'
      ELSE
        crtName = 'crt '//I2S(p)
      END IF

      ! Count the v and i variables of the circuit.
      nv = 0; ni = 0
      DO i=1,n
        Cvar => Circuit % CircuitVariables(i)
        IF(Cvar % isIvar) ni = ni + 1
        IF(Cvar % isVvar) nv = nv + 1
      END DO

      IF( nv + ni == 0 ) THEN
        CALL Warn('Circuits_ToMeshVariable','No voltage or current variables exists!')
        CYCLE
      END IF


      ! Go first through currents and then through voltages
      DO iv=1,2
        IF( Circuit % Harmonic ) THEN
          IF(iv==1) THEN
            varname =  crtname//' i re'
            varnameim =  crtname//' i im'
          ELSE
            varname = crtname//' v re'
            varnameim = crtname//' v im'
          END IF
        ELSE
          IF(iv==1) THEN
            varname =  crtname//' i'
          ELSE
            varname = crtname//' v'
          END IF
        END IF

        IF(iv==1) THEN
          nsize = ni
        ELSE
          nsize = nv
        END IF

        ! Get variable, if variable does not exist then we create here on-the-fly
        Var => VariableGet( Mesh % Variables,varname)
        IF(.NOT. ASSOCIATED( Var ) ) THEN
          CALL Info('Circuits_ToMeshVariable','Creating variable: '//TRIM(varname))
          CALL VariableAddVector( Mesh % Variables, Mesh, Solver,&
              varname,dofs=nsize,global=.TRUE.)
          Var => VariableGet( Mesh % Variables,varname)
        END IF
        CALL Info('Circuts_toMeshVariable','Filling variable: '//TRIM(VarName),Level=20)

        IF( Circuit % Harmonic ) THEN
          VarIm => VariableGet( Mesh % Variables,varnameim)
          IF(.NOT. ASSOCIATED( VarIm ) ) THEN
            CALL Info('Circuits_ToMeshVariable','Creating variable: '//TRIM(varnameim))
            CALL VariableAddVector( Mesh % Variables, Mesh, Solver,&
                varnameim,dofs=nsize,global=.TRUE.)
            VarIm => VariableGet( Mesh % Variables,varnameim)
          END IF
          CALL Info('Circuts_toMeshVariable','Filling variable: '//TRIM(VarNameim),Level=20)
       END IF


        ! Fill the currents or voltages
        m = 0
        DO i=1,n
          Cvar => Circuit % CircuitVariables(i)

          IF(iv==1 .AND. .NOT. CVar % isIvar ) CYCLE
          IF(iv==2 .AND. .NOT. Cvar % isVvar) CYCLE

          CALL Info('Circuts_toMeshVariable','Inserting variable '//I2S(CVar % ValueId)//': '&
              //TRIM(Circuit % names(i)),Level=20)

          m = m + 1
          Var % Values(m) = crt(Cvar % ValueId)
          IF(Circuit % Harmonic) THEN
            VarIm % Values(m) = crt(Cvar % ImValueId)
          END IF
        END DO
      END DO
    END DO

  END SUBROUTINE Circuits_ToMeshVariable


!------------------------------------------------------------------------------
!> Flat wire winding: the coil block is split into turn cells by the normalized
!> direction fields Alpha and Beta. The stacking direction (default Beta) is
!> divided into nStack cells and the other in-plane direction into nAcross
!> cells. Every cell carries the full component current and has its own
!> voltage dof, so the component voltage is V = sum_k V_k.
!>
!> Component keywords:
!>   Number of Turns        total turns, must be an integer (= number of cells)
!>   Stacking Direction     beta (default) or alpha: direction field along the stack
!>   Turns Across           cells across the stack (default 1), divides Number of Turns
!>   Electrode Boundaries   as for foil, used for the electrode area / DC resistance
!>   Fill Factor            conductor volume fraction along the wire (default 1), or
!>   Conductor Thickness    [+ Conductor Width] to compute it from the block lengths
!>
!> Circuit dofs: vvar = V, then V_1..V_n (AddIndex(k) offsets; harmonic uses 2k).
!> Cell k of a Gauss point: FlatWireCellIndex(nStack, nAcross, sStack, sAcross).
!------------------------------------------------------------------------------
  SUBROUTINE InitFlatWireComponent(Comp, CompParams, CompInd, ExtMaster)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: CompInd, ExtMaster
    INTEGER :: nturns
    LOGICAL :: Found
    CHARACTER(LEN=MAX_NAME_LEN) :: str

    IF (CoordinateSystemDimension() /= 3) &
        CALL Fatal('Circuits_Init','Flat wire coil type is implemented only in 3D!')

    Comp % nofturns = GetConstReal(CompParams, 'Number of Turns', Found)
    IF (.NOT. Found) CALL Fatal('Circuits_Init','Flat wire: Number of Turns not found!')
    nturns = NINT(Comp % nofturns)
    IF (nturns < 1 .OR. ABS(Comp % nofturns - nturns) > 1.0d-8) &
        CALL Fatal('Circuits_Init','Flat wire: Number of Turns must be a positive integer!')

    Comp % nAcross = GetInteger(CompParams, 'Turns Across', Found)
    IF (.NOT. Found) Comp % nAcross = 1
    IF (Comp % nAcross < 1 .OR. MOD(nturns, Comp % nAcross) /= 0) &
        CALL Fatal('Circuits_Init','Flat wire: Number of Turns must be divisible by Turns Across!')
    Comp % nStack = nturns / Comp % nAcross

    str = GetString(CompParams, 'Stacking Direction', Found)
    IF (.NOT. Found) str = 'beta'
    SELECT CASE (str)
    CASE ('alpha')
      Comp % StackAlongAlpha = .TRUE.
    CASE ('beta')
      Comp % StackAlongAlpha = .FALSE.
    CASE DEFAULT
      CALL Fatal('Circuits_Init','Flat wire: Stacking Direction must be alpha or beta!')
    END SELECT

    IF (.NOT. ASSOCIATED(VariableGet(CurrentModel % Mesh % Variables, 'Alpha'))) &
        CALL Fatal('Circuits_Init','Flat wire needs the direction field "Alpha"!')
    IF (.NOT. ASSOCIATED(VariableGet(CurrentModel % Mesh % Variables, 'Beta'))) &
        CALL Fatal('Circuits_Init','Flat wire needs the direction field "Beta"!')

    ! Current has one dof, voltage has the total and one dof per turn cell:
    ! dofs: V, V_1, V_2, ..., V_nturns
    Comp % ivar % dofs = 1
    Comp % ivar % pdofs = 0
    Comp % vvar % dofs = nturns + 1
    Comp % vvar % pdofs = nturns

    Comp % coilthickness = 1._dp

    Comp % ElArea = GetConstReal(CompParams, 'Electrode Area', Found)
    IF (.NOT. Found) THEN
      CALL ComputeElectrodeArea(Comp, CompParams, ExtMaster)
      WRITE(Message,'(A,ES12.5)') 'Component '//I2S(CompInd)//' "Electrode Area" is ',Comp % ElArea
      CALL Info('Circuits_Init',Message,Level=10)
    END IF
    Comp % N_j = Comp % nofturns / Comp % ElArea

    Comp % FillFactor = GetConstReal(CompParams, 'Fill Factor', Found)
    IF (.NOT. Found) THEN
      IF (ListCheckPresent(CompParams, 'Conductor Thickness')) THEN
        CALL ComputeFlatWireFillFactor(Comp, CompParams)
      ELSE
        Comp % FillFactor = 1._dp
      END IF
    END IF
    WRITE(Message,'(A,ES12.5)') 'Component '//I2S(CompInd)//' flat wire fill factor is ',Comp % FillFactor
    CALL Info('Circuits_Init',Message,Level=6)

    CALL ListAddConstReal(CompParams, 'Flat Wire Fill Factor', Comp % FillFactor)
    CALL ListAddInteger(CompParams, 'Flat Wire Stack Cells', Comp % nStack)
    CALL ListAddInteger(CompParams, 'Flat Wire Across Cells', Comp % nAcross)
    CALL ListAddLogical(CompParams, 'Flat Wire Stack Along Alpha', Comp % StackAlongAlpha)
!------------------------------------------------------------------------------
  END SUBROUTINE InitFlatWireComponent
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Foil sheet winding: the turn stack is modeled as conducting SHEETS, not as a
!> conducting continuum. The block is split into nCells cells along the stacking
!> direction (the turn normal) and each cell into nSegments strands across it
!> (the turn width). Cell k lumps foilsPerCell = N/nCells turns; strand (k,j)
!> carries the current density c_kj*t, t = grad(stack) x grad(across) (see
!> FoilSheetDirection), whose flux is the same through every section of the
!> strand, so the density follows the turn width. The intra-turn skin effect is
!> in the complex sheet conductivity (Sigma 33 / Sigma 33 im) and the intra-turn
!> proximity effect in the complex reluctivity (Nu 11/22/33), so the block
!> itself carries no volumetric eddy current.
!>
!> 'Stacking Direction' picks which direction field is the stacking normal:
!> alpha (the default) is a foil stack or a flatwise flat wire, beta is an
!> edgewise flat wire. Everything that distinguishes the stacking from the
!> across direction follows it - the cell and strand layout, the strand
!> direction, and which reluctivity components carry the complex stack
!> permeability.
!>
!> Component keywords:
!>   Number of Turns        number of foils N, must be an integer
!>   Stacking Direction     alpha (default, foils and flatwise flat wire) or
!>                          beta (edgewise flat wire): the field across the stack
!>   Sheet Cells            cells along the stacking direction (default N), must divide N;
!>                          0 = one cell per turn (N) above 0 Hz while the cells x
!>                          segments of all foil sheet components fit
!>                          FOIL_SHEET_AUTO_CELL_STRANDS, else fewer, the budget shared
!>                          in proportion to N, but not fewer than
!>                          cells of FOIL_SHEET_CELL_SKIN_DEPTHS stack skin depths
!>                          (DEV-1554); N in transient or several-frequency runs, 1 at
!>                          DC. Not sized by the mesh: the clipping integrates any cell
!>                          exactly (DEV-1545); the strand piece buffer may still lower
!>                          it (FoilSheetFitPieceBuffer)
!>   Sheet Segments         strands across the stack per cell (default 16)
!>   Sheet Sublayers        strand layers through the thickness of one turn
!>                          (default 1 = one uniform current layer per turn,
!>                          0 = chosen from t/delta at the run frequency: stacked
!>                          along Alpha three for 0.5 < t/delta <=
!>                          FOIL_SHEET_SUBLAYER_FOIL_MAX_RATIO and one otherwise on any
!>                          mesh; stacked along Beta kept on elements up to one skin
!>                          depth and, while an element spans at most
!>                          FOIL_SHEET_SUBLAYER_ELEMENT_LAYERS sub-layers, up to
!>                          FOIL_SHEET_SUBLAYER_ELEMENT_SKIN_DEPTHS; one layer per turn
!>                          on a coarser mesh)
!>   Electrode Area         or Electrode Boundaries, as for foil winding; neither
!>                          enters the DC resistance, which comes from the strands
!>   Sigma 33 [im]          complex sheet conductivity (harmonic)
!>   Homogenization Model + Nu 11/22/33 [im]   complex reluctivity via RotM
!>
!> Circuit dofs: vvar = V, V_1..V_nCells, then c_kj cell by cell.
!------------------------------------------------------------------------------
!> True when every independent variable a keyword depends on can be resolved.
!> ListGetReal Fatals on a missing one, and 'Sheet Conductivity' is written as a
!> function of Temperature by a SIF that may also be run without any temperature
!> field, so the dependency must be checked before the first evaluation. The
!> accepted forms mirror ListParseStrToVars: a variable, 'coordinate',
!> 'prev <var>', a plain number, or another keyword of the same list.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetDepsResolved(ptr, CompParams, Missing) RESULT(Ok)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueListEntry_t), POINTER :: ptr
    TYPE(ValueList_t), POINTER :: CompParams
    CHARACTER(LEN=MAX_NAME_LEN) :: Missing
    LOGICAL :: Ok
    TYPE(ValueListEntry_t), POINTER :: kptr
    TYPE(Variable_t), POINTER :: Var
    LOGICAL :: Found
    INTEGER :: l0, l1, slen

    Ok = .TRUE.
    Missing = ' '
    slen = ptr % DepNameLen
    IF (slen <= 0) RETURN

    l0 = 1
    DO WHILE (.TRUE.)
      DO WHILE (ptr % DependName(l0:l0) == ' ')
        l0 = l0 + 1
        IF (l0 > slen) EXIT
      END DO
      IF (l0 > slen) EXIT

      l1 = INDEX(ptr % DependName(l0:slen), ',')
      IF (l1 > 0) THEN
        l1 = l0 + l1 - 2
      ELSE
        l1 = slen
      END IF

      IF (ptr % DependName(l0:l1) /= 'coordinate') THEN
        Var => VariableGet(CurrentModel % Variables, TRIM(ptr % DependName(l0:l1)))
        IF (.NOT. ASSOCIATED(Var) .AND. l1-l0 > 5) THEN
          IF (ptr % DependName(l0:l0+4) == 'prev ') &
              Var => VariableGet(CurrentModel % Variables, TRIM(ptr % DependName(l0+5:l1)))
        END IF
        IF (.NOT. ASSOCIATED(Var)) THEN
          IF (VERIFY(ptr % DependName(l0:l1),'-.0123456789eE') /= 0) THEN
            kptr => ListFind(CompParams, ptr % DependName(l0:l1), Found)
            IF (.NOT. Found) THEN
              Ok = .FALSE.
              Missing = ptr % DependName(l0:l1)
              RETURN
            END IF
          END IF
        END IF
      END IF

      l0 = l1 + 2
      IF (l0 > slen) EXIT
    END DO
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetDepsResolved
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> 'Sheet Conductivity' as one number for the whole component. A constant takes
!> the plain path and stays bit identical. A Real function -- TRAFOLO writes the
!> winding conductivity as sigma(Temperature) and re-solves the electromagnetic
!> problem inside a thermal iteration -- is evaluated at the nodes of the block
!> elements and averaged over the block volume, MPI reduced so that every
!> partition derives exactly the same material. 'Varies' reports the function
!> case, which is what makes the value worth recomputing on every solver call.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetBlockConductivity(CompParams, Found, Varies) RESULT(sgm)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    LOGICAL :: Found, Varies
    REAL(KIND=dp) :: sgm
    TYPE(ValueListEntry_t), POINTER :: ptr
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), sNod(:)
    REAL(KIND=dp), POINTER :: sPtr(:)
    REAL(KIND=dp) :: sInt, vol, detJ, smin, smax
    CHARACTER(LEN=MAX_NAME_LEN) :: Missing
    INTEGER :: e, n, gp, nmax
    LOGICAL :: stat, Found2, DepsOk

    sgm = 0._dp
    Varies = .FALSE.
    ptr => ListFind(CompParams, 'Sheet Conductivity', Found)
    IF (.NOT. Found) RETURN

    IF (ptr % TYPE == LIST_TYPE_CONSTANT_SCALAR .OR. &
        ptr % TYPE == LIST_TYPE_CONSTANT_SCALAR_STR) THEN
      sgm = ListGetConstReal(CompParams, 'Sheet Conductivity', Found)
      RETURN
    END IF

    ! The keyword is a function. Without its argument there is nothing to
    ! evaluate, so say so and let the caller keep the value it already has
    ! rather than Fatal deep inside the list machinery. The decision is taken
    ! over all partitions, as the reductions below are collective.
    DepsOk = FoilSheetDepsResolved(ptr, CompParams, Missing)
    IF (ParEnv % PEs > 1) DepsOk = ParallelReduction(MERGE(1._dp, 0._dp, DepsOk), 1) > 0.5_dp
    IF (.NOT. DepsOk) THEN
      IF (LEN_TRIM(Missing) == 0) Missing = 'a variable missing on another partition'
      CALL Warn('Circuits_Init','Foil sheet "Sheet Conductivity" depends on ['// &
          TRIM(Missing)//'], which does not exist; keeping the previous value')
      Found = .FALSE.
      RETURN
    END IF

    Varies = .TRUE.
    Mesh => CurrentModel % Mesh
    nmax = Mesh % MaxElementNodes
    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), sNod(nmax))
    sInt = 0._dp
    vol = 0._dp
    smin = HUGE(1._dp)
    smax = -HUGE(1._dp)

    DO e = 1, GetNOFActive()
      Element => GetActiveElement(e)
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      n = GetElementNOFNodes(Element)
      sPtr => GetReal(CompParams, 'Sheet Conductivity', Found2, Element)
      IF (.NOT. Found2) CYCLE
      sNod(1:n) = sPtr(1:n)
      smin = MIN(smin, MINVAL(sNod(1:n)))
      smax = MAX(smax, MAXVAL(sNod(1:n)))
      CALL GetElementNodes(Nodes, Element)
      IP = GaussPoints(Element)
      DO gp = 1, IP % n
        stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
            detJ, Basis, dBasisdx)
        sInt = sInt + IP % s(gp) * detJ * SUM(sNod(1:n)*Basis(1:n))
        vol  = vol  + IP % s(gp) * detJ
      END DO
    END DO
    DEALLOCATE(Basis, dBasisdx, sNod)

    sInt = ParallelReduction(sInt)
    vol  = ParallelReduction(vol)
    smin = ParallelReduction(smin, 1)
    smax = ParallelReduction(smax, 2)
    IF (vol <= 0._dp) THEN
      CALL Warn('Circuits_Init','Foil sheet block has no volume, cannot average "Sheet Conductivity"')
      Found = .FALSE.
      RETURN
    END IF

    ! A function that happens to be uniform over the block -- a sigma(T) written
    ! with a zero temperature coefficient, or a uniform temperature -- must give
    ! back exactly the number it evaluates to, so that it is bit identical to
    ! the same value written as a constant. sInt/vol is only equal to it to
    ! rounding.
    IF (smax == smin) THEN
      sgm = smin
    ELSE
      sgm = sInt / vol
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetBlockConductivity
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> True when the simulation carries several frequencies: a 'Frequency' array, or
!> a frequency that is a function (of time, say), in the Simulation section or
!> in the AV solver. The automatic layout fixes the circuit dof layout and is
!> resolved once at init, so it cannot follow such a run.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetSeveralFrequencies() RESULT(FreqVaries)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    LOGICAL :: FreqVaries
    REAL(KIND=dp), POINTER :: fptr(:,:)
    LOGICAL :: Found
    TYPE(ValueList_t), POINTER :: Lst
    TYPE(ValueListEntry_t), POINTER :: ptr
    CHARACTER(LEN=17), PARAMETER :: FreqKey(2) = ['Frequency        ', 'Angular Frequency']
    INTEGER :: il, ik

    FreqVaries = .FALSE.
    DO il = 1, 2
      IF (il == 1) THEN
        Lst => CurrentModel % Simulation
      ELSE
        IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel)) EXIT
        IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel % ASolver)) EXIT
        Lst => CurrentModel % CircuitModel % ASolver % Values
      END IF
      DO ik = 1, 2
        ptr => ListFind(Lst, TRIM(FreqKey(ik)), Found)
        IF (.NOT. Found) CYCLE
        IF (ANY(ptr % TYPE == [LIST_TYPE_VARIABLE_SCALAR, LIST_TYPE_VARIABLE_SCALAR_STR, &
            LIST_TYPE_CONSTANT_SCALAR_PROC, LIST_TYPE_VARIABLE_TENSOR, &
            LIST_TYPE_VARIABLE_TENSOR_STR])) FreqVaries = .TRUE.
      END DO
    END DO
    IF (.NOT. FreqVaries) THEN
      fptr => ListGetConstRealArray(CurrentModel % Simulation, 'Frequency', Found)
      IF (Found) FreqVaries = SIZE(fptr) > 1
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetSeveralFrequencies
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> How many turn cells the stack needs: 'Sheet Cells = 0'. The turns of a cell
!> share one current distribution across the width, so a cell that lumps turns
!> lets current circulate between turns that are in series and loses the gap
!> fringing loss of the turn next to the gap, already at 50 Hz. So above 0 Hz
!> each turn gets a cell while the cells x segments of all foil sheet
!> components fit FOIL_SHEET_AUTO_CELL_STRANDS; past that the budget left by
!> components with explicit cells is shared among the automatic ones in
!> proportion to their turns (FoilSheetStrandPlan), and a component takes the
!> largest divisor of N that fits its share, but never fewer than the stack skin depth
!> rule asks for (the fewest cells at most FOIL_SHEET_CELL_SKIN_DEPTHS delta_h
!> thick, delta_h = sqrt(2/(omega mu0 sigma ff))), so a large winding at 50 Hz
!> lumps as it did before DEV-1554 and no winding lumps more. A transient and a
!> several-frequency run take one cell per turn, DC one cell, where the uniform
!> sheet current gives the exact ring Rdc. Not tied to the mesh (DEV-1545): the
!> strand clipping integrates a cell of any thickness exactly.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetAutoCells(CompParams, nfoils, blkT, nSeg) RESULT(nCells)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: nfoils, nSeg
    REAL(KIND=dp) :: blkT
    INTEGER :: nCells
    REAL(KIND=dp) :: omega, sgm, ff, deltaH, mu0
    INTEGER :: d, nSkin
    INTEGER(KIND=8) :: nBudget, nFixed, nNeed, nTurnsAuto
    LOGICAL :: Found, Varies
    CHARACTER(LEN=32) :: DepthStr

    mu0 = 4.0d-7 * PI
    nCells = nfoils
    IF (TRIM(ListGetString(CurrentModel % Simulation,'Simulation Type',Found)) == 'transient') THEN
      DepthStr = 'none (transient)'
    ELSE IF (FoilSheetSeveralFrequencies()) THEN
      DepthStr = 'none (several frequencies)'
    ELSE
      omega = GetAngularFrequency(Found = Found)
      IF (.NOT. Found) omega = 0._dp
      IF (omega <= 0._dp) THEN
        nCells = 1
        DepthStr = 'infinite (DC)'
      ELSE
        sgm = FoilSheetBlockConductivity(CompParams, Found, Varies)
        IF (.NOT. Found .OR. sgm <= 0._dp) THEN
          DepthStr = 'none (no conductivity)'
        ELSE
          ff = GetConstReal(CompParams, 'Fill Factor', Found)
          IF (.NOT. Found .OR. ff <= 0._dp) ff = 1._dp
          deltaH = SQRT(2._dp / (omega * mu0 * sgm * ff))
          nSkin = nfoils
          DO d = 1, nfoils - 1
            IF (MOD(nfoils, d) == 0 .AND. blkT / d <= FOIL_SHEET_CELL_SKIN_DEPTHS * deltaH) THEN
              nSkin = d
              EXIT
            END IF
          END DO
          CALL FoilSheetStrandPlan(nFixed, nNeed, nTurnsAuto)
          IF (nFixed + nNeed <= FOIL_SHEET_AUTO_CELL_STRANDS) THEN
            nBudget = INT(nfoils, 8) * MAX(1, nSeg)
          ELSE
            nBudget = MAX(0_8, FOIL_SHEET_AUTO_CELL_STRANDS - nFixed) * nfoils / MAX(1_8, nTurnsAuto)
          END IF
          DO d = nfoils, 1, -1
            IF (MOD(nfoils, d) == 0 .AND. (INT(d, 8) * MAX(1, nSeg) <= nBudget .OR. d <= nSkin)) EXIT
          END DO
          nCells = MAX(1, d)
          WRITE(DepthStr,'(ES10.4,A)') deltaH, ' m'
          WRITE(Message,'(A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'Foil sheet automatic cells: strands wanted ', &
              nFixed + nNeed, ' of ', FOIL_SHEET_AUTO_CELL_STRANDS, ', this component ', nBudget, &
              ', skin depth rule ', nSkin, ' cells, ', nCells, ' cells'
          CALL Info('Circuits_Init', Message, Level=3)
        END IF
      END IF
    END IF

    WRITE(Message,'(A,A,A,ES10.4,A,I0,A)') 'Foil sheet automatic cells: stack skin depth ', &
        TRIM(DepthStr), ', cell thickness ', blkT / nCells, ' m, ', nfoils / nCells, ' turns per cell'
    CALL Info('Circuits_Init', Message, Level=3)
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetAutoCells
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> The strands the foil sheet components of the model ask for, for the shared
!> budget of FoilSheetAutoCells: nFixed = cells x segments of the components
!> whose cells are given (default N), nNeed = N x segments of those with
!> 'Sheet Cells = 0', nTurnsAuto = their turns; a winding whose automatic cells
!> fall back to one per turn (no sheet conductivity) is fixed. Passive components
!> are left out, as everywhere else, by their keyword, not by the elements a
!> partition owns. The field ranges of every winding are published first and the
!> automatic segments are measured as FoilSheetAutoLayout will (same fields, same
!> ParallelReductions on every partition), so the plan is the same on each and
!> whichever winding is initialized first. Worked out once; the keywords do not
!> change. The sums are 8 byte integers: turns x segments overflows 32 bits.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetStrandPlan(nFixed, nNeed, nTurnsAuto)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER(KIND=8) :: nFixed, nNeed, nTurnsAuto
    INTEGER(KIND=8), SAVE :: sFixed = 0, sNeed = 0, sTurns = 0
    LOGICAL, SAVE :: Planned = .FALSE.
    TYPE(ValueList_t), POINTER :: Lst
    INTEGER(KIND=8) :: n, nc, ns
    INTEGER :: i, nel
    REAL(KIND=dp) :: blkT, blkH, elemH, turns, sgm
    LOGICAL :: Found, Varies

    IF (.NOT. Planned) THEN
      DO i = 1, CurrentModel % NumberOfComponents
        Lst => CurrentModel % Components(i) % Values
        IF (.NOT. FoilSheetInPlan(Lst)) CYCLE
        IF (.NOT. (ListCheckPresent(Lst, 'Foil Sheet Alpha Range') .AND. &
            ListCheckPresent(Lst, 'Foil Sheet Beta Range'))) CALL SetSheetFieldRanges(i, Lst)
      END DO
      DO i = 1, CurrentModel % NumberOfComponents
        Lst => CurrentModel % Components(i) % Values
        IF (.NOT. FoilSheetInPlan(Lst)) CYCLE
        turns = GetConstReal(Lst, 'Number of Turns', Found)
        IF (.NOT. Found .OR. turns < 1._dp .OR. turns > REAL(HUGE(1), dp)) CYCLE
        n = NINT(turns, KIND=8)
        IF (ABS(turns - n) > 1.0d-8) CYCLE
        nc = GetInteger(Lst, 'Sheet Cells', Found)
        IF (.NOT. Found) nc = n
        ns = GetInteger(Lst, 'Sheet Segments', Found)
        IF (.NOT. Found) ns = 16
        IF (ns <= 0) THEN
          CALL FoilSheetMeasureBlock(Lst, TRIM(ListGetString(Lst, 'Stacking Direction', Found)) /= 'beta', &
              blkT, blkH, elemH, nel)
          ns = FoilSheetAutoSegments(blkH, elemH)
        END IF
        IF (nc <= 0) THEN
          sgm = FoilSheetBlockConductivity(Lst, Found, Varies)
          IF (.NOT. Found .OR. sgm <= 0._dp) nc = n
        END IF
        IF (nc <= 0) THEN
          sNeed = sNeed + n * ns
          sTurns = sTurns + n
        ELSE
          sFixed = sFixed + nc * ns
        END IF
      END DO
      Planned = .TRUE.
    END IF
    nFixed = sFixed; nNeed = sNeed; nTurnsAuto = sTurns
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetStrandPlan
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> A foil sheet component that takes part in the shared cell budget: not a
!> passive one, which has no elements and no layout. Replicated metadata only.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetInPlan(Lst) RESULT(InPlan)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: Lst
    LOGICAL :: InPlan, Found

    InPlan = TRIM(ListGetString(Lst, 'Coil Type', Found)) == 'foil sheet' .AND. &
        .NOT. ListGetLogical(Lst, 'Passive Component', Found)
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetInPlan
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> How many strand layers one turn needs at this frequency, and whether the mesh
!> can carry them. One uniform current layer per turn is exact while the turn is
!> thin against the skin depth; past that the current redistributes through the
!> thickness and the single layer under-predicts Rac, so the layer count follows
!> the thickness in skin depths.
!>
!> Sub-layers only pay off when the FE field resolves the flux between the
!> bands, which is what drives the current from one band to the next; bands
!> inside one first-order element see its uniform field only, so their
!> redistribution is too strong and Rac too high. A winding stacked along
!> Alpha (foil) sees a field parallel to the turn, which the one-layer skin
!> factor handles, so it takes three layers for 0.5 < t/delta <=
!> FOIL_SHEET_SUBLAYER_FOIL_MAX_RATIO and one otherwise, on any mesh. Stacked
!> along Beta (edgewise flat wire) the gap fringing crosses the turn thickness
!> and the layers stay on elements up to one skin depth, and up to
!> FOIL_SHEET_SUBLAYER_ELEMENT_SKIN_DEPTHS skin depths while an element spans
!> at most FOIL_SHEET_SUBLAYER_ELEMENT_LAYERS sub-layers of t/m (DEV-1545): on
!> a coarser mesh the layers are vetoed and the single-layer model, with its
!> own known error, is the better of the two.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetAutoSublayers(tfoil, sgm, elemH, StackAlongAlpha) RESULT(m)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: tfoil, sgm, elemH
    LOGICAL :: StackAlongAlpha
    INTEGER :: m
    REAL(KIND=dp) :: omega, delta, ratio, mu0, tsub
    LOGICAL :: Found
    CHARACTER(LEN=48) :: Limit

    mu0 = 4.0d-7 * PI

    ! Transient has no single frequency to size the layers with, and the strand
    ! skin ladder and the reluctivity ladder are derived for one layer per turn.
    IF (TRIM(ListGetString(CurrentModel % Simulation,'Simulation Type',Found)) == 'transient') THEN
      m = 1
      CALL Info('Circuits_Init', &
          'Foil sheet transient: automatic sub-layers resolve to one layer per turn', Level=3)
      RETURN
    END IF

    ! The count fixes the circuit dof layout, so it is resolved once at init.
    ! A SIF that scans several frequencies, as a 'Frequency' array or as a
    ! frequency that is a function (of time, say), keeps the first one's choice.
    IF (FoilSheetSeveralFrequencies()) CALL Warn('Circuits_Init', &
        'Foil sheet: "Sheet Sublayers = 0" is resolved once at init, but this '// &
        'simulation carries several frequencies; give "Sheet Sublayers" explicitly.')
    omega = GetAngularFrequency(Found = Found)
    IF (.NOT. Found) omega = 0._dp
    ratio = 0._dp
    delta = HUGE(delta)
    IF (omega > 0._dp .AND. sgm > 0._dp) THEN
      delta = SQRT(2._dp / (omega * mu0 * sgm))
      ratio = tfoil / delta
    END IF

    IF (ratio <= 0.5_dp) THEN
      m = 1
    ELSE IF (StackAlongAlpha) THEN
      ! Foil: above the limit one layer was the closest to FEMM at most points tried, sub-layers up to +130 %.
      m = MERGE(3, 1, ratio <= FOIL_SHEET_SUBLAYER_FOIL_MAX_RATIO)
    ELSE IF (ratio <= 2._dp) THEN
      m = 3
    ELSE
      m = 5
    END IF
    IF (StackAlongAlpha) THEN
      WRITE(Message,'(A,F8.3,A,I0)') 'Foil sheet automatic sub-layers (stacked along Alpha): t/delta = ', &
          ratio, ' gives Sheet Sublayers = ', m
    ELSE
      WRITE(Message,'(A,F8.3,A,I0)') 'Foil sheet automatic sub-layers: t/delta = ', ratio, &
          ' gives Sheet Sublayers = ', m
    END IF
    CALL Info('Circuits_Init', Message, Level=3)

    ! Foil keeps its three layers on a coarse mesh: closer to FEMM than one layer at 3 of 5 points checked.
    IF (.NOT. StackAlongAlpha .AND. m > 1 .AND. elemH > delta) THEN
      tsub = tfoil / m
      Limit = ' '
      IF (elemH > FOIL_SHEET_SUBLAYER_ELEMENT_SKIN_DEPTHS * delta) THEN
        Limit = 'over the skin depth limit'
      ELSE IF (elemH > FOIL_SHEET_SUBLAYER_ELEMENT_LAYERS * tsub) THEN
        Limit = 'over one skin depth and the sub-layer limit'
      END IF
      IF (Limit /= ' ') THEN
        WRITE(Message,'(A,F8.3,A,F8.3,A)') 'Foil sheet: the coil mesh is too coarse for sub-layers ' // &
            '(element '//TRIM(Limit)//'), element / skin depth = ', elemH / delta, &
            ', element / sub-layer thickness = ', elemH / tsub, &
            '; using one layer per turn and its own skin factor'
        CALL Info('Circuits_Init', Message, Level=3)
        m = 1
      END IF
    END IF
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetAutoSublayers
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Harmonic sheet material from the physics: the complex sheet conductivity and
!> the complex in-plane reluctivity at the current angular frequency, written
!> only where the SIF did not give them (the ownership is decided once, in
!> InitFoilSheetMaterial, before anything is written). Shared by the init and by
!> the per-call refresh of a temperature dependent 'Sheet Conductivity'.
!------------------------------------------------------------------------------
  SUBROUTINE SetFoilSheetHarmonicMaterial(CompParams, tfoil, ff, sgm, StackAlongAlpha, nSub)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    REAL(KIND=dp) :: tfoil, ff, sgm
    LOGICAL :: StackAlongAlpha
    INTEGER :: nSub
    REAL(KIND=dp) :: tau0, sdc, omega, mu0, tsub
    COMPLEX(KIND=dp) :: u, th, sigs, mue, nue
    LOGICAL :: Homog, Found, FoundFreq
    INTEGER :: dStack, dPlane(2), d
    COMPLEX(KIND=dp), PARAMETER :: im = (0._dp,1._dp)

    ! Every strand is one sub-layer of a turn, so the 1-D skin solution the
    ! sheet coefficients come from is the one of a plate of thickness t/nSub.
    mu0 = 4.0d-7 * PI
    tsub = tfoil / nSub
    tau0 = mu0 * sgm * tsub**2 / 4._dp
    ! One band per turn smears the copper over the pitch, so its conductivity
    ! carries the fill factor. Copper only bands are the copper itself.
    IF (nSub > 1) THEN
      sdc = sgm
    ELSE
      sdc = ff * sgm
    END IF
    CALL ListAddConstReal(CompParams, 'Foil Sheet Tau0', tau0)
    CALL ListAddConstReal(CompParams, 'Foil Sheet Sigma DC', sdc)

    omega = GetAngularFrequency(Found = FoundFreq)
    IF (.NOT. FoundFreq) omega = 0._dp
    IF (omega < 0._dp) RETURN
    CALL ListAddConstReal(CompParams, 'Foil Sheet Omega', omega)

    ! Frequency = 0 is an ordinary case: the harmonic solver is driven there for
    ! the DC resistance and inductance points. FoilSheetTanhOverU is 1 at omega
    ! = 0, which leaves the real DC sheet conductivity ff*sigma and the plain air
    ! reluctivity, the exact DC limit.
    u  = SQRT(im * omega * tau0)
    th = FoilSheetTanhOverU(u)

    IF (GetLogical(CompParams, 'Foil Sheet Derive Sigma 33', Found)) THEN
      sigs = sdc * th
      CALL ListAddConstReal(CompParams, 'Sigma 33', REAL(sigs, KIND=dp))
      CALL ListAddConstReal(CompParams, 'Sigma 33 im', AIMAG(sigs))
      WRITE(Message,'(A,ES12.5,SP,ES12.5,A)') 'Foil sheet Sigma 33 = ', &
          REAL(sigs, KIND=dp), AIMAG(sigs), ' i'
      CALL Info('Circuits_Init', Message, Level=3)
    END IF

    Homog = GetLogical(CompParams, 'Homogenization Model', Found)
    IF (.NOT. Found) Homog = .FALSE.
    IF (Homog .AND. GetLogical(CompParams, 'Foil Sheet Derive Nu', Found)) THEN
      mue = mu0 * ((1._dp - ff) + ff * th)
      nue = 1._dp / mue
      CALL FoilSheetNuDirections(StackAlongAlpha, dStack, dPlane)
      ! A thin layer drives no eddy loop for a field along its own normal, so
      ! only the two in-plane directions get the complex stack permeability.
      CALL ListAddConstReal(CompParams, FoilSheetNuKey(dStack), 1._dp / mu0)
      DO d = 1, 2
        CALL ListAddConstReal(CompParams, FoilSheetNuKey(dPlane(d)), REAL(nue, KIND=dp))
        CALL ListAddConstReal(CompParams, FoilSheetNuKey(dPlane(d))//' im', AIMAG(nue))
      END DO
      WRITE(Message,'(A,ES12.5,SP,ES12.5,A)') 'Foil sheet '//FoilSheetNuKey(dPlane(1))// &
          ' = '//FoilSheetNuKey(dPlane(2))//' = ', REAL(nue, KIND=dp), AIMAG(nue), ' i'
      CALL Info('Circuits_Init', Message, Level=3)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE SetFoilSheetHarmonicMaterial
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Refresh the derived harmonic sheet material when its inputs change: a
!> temperature dependent 'Sheet Conductivity' (a thermal iteration updates the
!> temperature field) or the frequency (a sweep within one run). Called on every
!> harmonic circuits solver call. Explicit 'Sigma 33' / 'Nu 33' are never
!> overwritten, and the sub-layer count chosen at init stays.
!------------------------------------------------------------------------------
  SUBROUTINE UpdateFoilSheetMaterial(CompParams)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    REAL(KIND=dp) :: tfoil, ff, sgm, omega, omegaUsed
    INTEGER :: nSub
    LOGICAL :: FoundT, FoundF, FoundS, Found, Varies, StackAlongAlpha, FoundFreq, FoundW

    IF (.NOT. GetLogical(CompParams, 'Foil Sheet Sigma Varies', Found)) THEN
      ! 'Foil Sheet Omega' is stored by each derivation; without it nothing was derived.
      omegaUsed = GetConstReal(CompParams, 'Foil Sheet Omega', FoundW)
      IF (.NOT. FoundW) RETURN
      omega = GetAngularFrequency(Found = FoundFreq)
      IF (.NOT. FoundFreq) omega = 0._dp
      IF (ABS(omega - omegaUsed) <= 1.0d-12 * MAX(1._dp, ABS(omegaUsed))) RETURN
    END IF

    tfoil = GetConstReal(CompParams, 'Foil Thickness', FoundT)
    ff    = GetConstReal(CompParams, 'Fill Factor', FoundF)
    sgm   = FoilSheetBlockConductivity(CompParams, FoundS, Varies)
    IF (.NOT. (FoundT .AND. FoundF .AND. FoundS)) RETURN
    StackAlongAlpha = GetLogical(CompParams, 'Foil Sheet Stack Along Alpha', Found)
    IF (.NOT. Found) StackAlongAlpha = .TRUE.
    nSub = GetInteger(CompParams, 'Foil Sheet Sublayers', Found)
    IF (.NOT. Found .OR. nSub < 1) nSub = 1

    WRITE(Message,'(A,ES12.5)') 'Foil sheet mean sheet conductivity = ', sgm
    CALL Info('Circuits_Init', Message, Level=3)
    CALL SetFoilSheetHarmonicMaterial(CompParams, tfoil, ff, sgm, StackAlongAlpha, nSub)
!------------------------------------------------------------------------------
  END SUBROUTINE UpdateFoilSheetMaterial
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Derive everything the foil sheet needs from the three physical keywords
!> 'Foil Thickness', 'Fill Factor' and 'Sheet Conductivity', so that the SIF
!> writer supplies physics and Elmer owns the homogenization formulas. tau0 and
!> the DC sheet conductivity are stored for the transient ladders. In harmonic
!> mode the complex sheet conductivity and in-plane reluctivity are filled in
!> here, but only where the SIF did not give them explicitly: an explicit
!> 'Sigma 33' or 'Nu 22' always wins, which keeps hand written SIFs valid.
!------------------------------------------------------------------------------
  SUBROUTINE InitFoilSheetMaterial(CompParams, StackAlongAlpha, nSub)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    LOGICAL :: StackAlongAlpha
    INTEGER :: nSub
    REAL(KIND=dp) :: tfoil, ff, sgm, tau0, sdc, mu0
    REAL(KIND=dp) :: nuinf, rr(MaxHomogLadderOrder), tt(MaxHomogLadderOrder), arr(MaxHomogLadderOrder,1)
    INTEGER :: nlad, nlk, dStack, dPlane(2), d
    LOGICAL :: FoundT, FoundF, FoundS, HavePhys, Homog, Found, Transient
    LOGICAL :: SigmaVaries

    mu0 = 4.0d-7 * PI
    CALL FoilSheetNuDirections(StackAlongAlpha, dStack, dPlane)
    tfoil = GetConstReal(CompParams, 'Foil Thickness', FoundT)
    ff    = GetConstReal(CompParams, 'Fill Factor', FoundF)
    sgm   = FoilSheetBlockConductivity(CompParams, FoundS, SigmaVaries)
    HavePhys = FoundT .AND. FoundF .AND. FoundS

    ! Who owns the derived material has to be decided here, before anything is
    ! written: an explicit 'Sigma 33' or 'Nu 33' in the SIF always wins, and
    ! after the first derivation both keywords are present whoever wrote them.
    ! 'Nu 33' is the marker because Gamma is in the turn plane for either
    ! stacking direction, so it is derived in both cases.
    CALL ListAddLogical(CompParams, 'Foil Sheet Derive Sigma 33', &
        HavePhys .AND. .NOT. ListCheckPresent(CompParams,'Sigma 33'))
    CALL ListAddLogical(CompParams, 'Foil Sheet Derive Nu', &
        HavePhys .AND. .NOT. ListCheckPresent(CompParams,'Nu 33'))
    ! Only worth refreshing when the derivation actually uses it.
    CALL ListAddLogical(CompParams, 'Foil Sheet Sigma Varies', SigmaVaries .AND. HavePhys)

    IF (HavePhys) THEN
      IF (tfoil <= 0._dp) CALL Fatal('Circuits_Init','Foil sheet: "Foil Thickness" must be positive!')
      IF (ff <= 0._dp .OR. ff > 1._dp) CALL Fatal('Circuits_Init','Foil sheet: "Fill Factor" must be in (0,1]!')
      IF (sgm <= 0._dp) CALL Fatal('Circuits_Init','Foil sheet: "Sheet Conductivity" must be positive!')
      tau0 = mu0 * sgm * tfoil**2 / 4._dp
      ! SetFoilSheetHarmonicMaterial writes the values the run actually uses,
      ! with the sub-layer thickness and, for copper bands, no ff smearing.
      ! These are the one-band-per-turn defaults the transient ladder needs.
      sdc  = ff * sgm
      CALL ListAddConstReal(CompParams, 'Foil Sheet Tau0', tau0)
      CALL ListAddConstReal(CompParams, 'Foil Sheet Sigma DC', sdc)
      WRITE(Message,'(A,ES12.5,A,ES12.5,A,ES12.5)') 'Foil sheet physics: t = ', tfoil, &
          ', ff = ', ff, ', sigma = ', sgm
      CALL Info('Circuits_Init', Message, Level=3)
      IF (nSub > 1) THEN
        WRITE(Message,'(A,I0,A,ES12.5,A)') 'Foil sheet sub-layers: ', nSub, &
            ' per turn, the sheet coefficients use t/nSub = ', tfoil / nSub, ' m'
        CALL Info('Circuits_Init', Message, Level=3)
      END IF
      IF (nSub == 1) THEN
        WRITE(Message,'(A,ES12.5,A,ES12.5)') 'Foil sheet derived: tau0 = ', tau0, &
            ' s, DC sheet conductivity = ', sdc
        CALL Info('Circuits_Init', Message, Level=3)
      END IF
    END IF

    Transient = (TRIM(ListGetString(CurrentModel % Simulation,'Simulation Type',Found)) == 'transient')

    ! The transient material, and the reluctivity and strand skin ladders built
    ! from it, are fixed here at the first circuits call: a 'Sheet Conductivity'
    ! function of Temperature and LossFactor is averaged over the block with the
    ! values of the initial conditions or of a restart file, both loaded before
    ! the first timestep. Init only, since the transient SIF writer keeps
    ! Temperature fixed over a run; a thermal iteration is a new run from the
    ! new temperature.
    IF (Transient) THEN
      IF (nSub /= 1) CALL Fatal('Circuits_Init', &
          'Foil sheet transient supports "Sheet Sublayers = 1" only; the strand '// &
          'skin ladder and the reluctivity ladder are derived for one layer per turn.')
      IF (.NOT. HavePhys) CALL Fatal('Circuits_Init', &
          'Foil sheet transient needs "Foil Thickness", "Fill Factor" and "Sheet Conductivity"!')

      ! In transient the in-plane reluctivity becomes a Foster ladder. Derive it
      ! here from the same physics the harmonic closed form uses and publish it
      ! as the ordinary ladder keywords, so the AV solver reads one uniform form
      ! whoever wrote it. An explicit 'Nu 22 Residues' in the SIF wins.
      ! Post processing wants a conductivity; in transient that is the DC one,
      ! since the skin correction is carried by the strand ladder.
      IF (.NOT. ListCheckPresent(CompParams,'Sigma 33')) &
          CALL ListAddConstReal(CompParams, 'Sigma 33', sdc)

      Homog = GetLogical(CompParams, 'Homogenization Model', Found)
      IF (.NOT. Found) Homog = .FALSE.
      IF (Homog .AND. .NOT. ListCheckPresent(CompParams,'Nu 33 Residues')) THEN
        nlad = GetInteger(CompParams, 'Homogenization Ladder Order', Found)
        IF (.NOT. Found) nlad = 4
        CALL FoilSheetNuFoster(tau0, ff, nlad, nuinf, rr(1:nlad), tt(1:nlad))

        CALL ListAddConstReal(CompParams, FoilSheetNuKey(dStack)//' y0', 1._dp/mu0)
        ! Post processing still wants a plain reluctivity; give it the DC value
        ! of the same ladder, nu(0) = nu_inf + sum r_k, which for a non magnetic
        ! foil is 1/mu0 whatever the fill factor.
        CALL ListAddConstReal(CompParams, FoilSheetNuKey(dStack), 1._dp/mu0)
        DO d = 1, 2
          CALL ListAddConstReal(CompParams, FoilSheetNuKey(dPlane(d))//' y0', nuinf)
          arr = 0._dp
          arr(1:nlad,1) = rr(1:nlad)
          CALL ListAddConstRealArray(CompParams, FoilSheetNuKey(dPlane(d))//' Residues', &
              nlad, 1, arr(1:nlad,1:1))
          arr(1:nlad,1) = tt(1:nlad)
          CALL ListAddConstRealArray(CompParams, FoilSheetNuKey(dPlane(d))//' Taus', &
              nlad, 1, arr(1:nlad,1:1))
          CALL ListAddConstReal(CompParams, FoilSheetNuKey(dPlane(d)), nuinf + SUM(rr(1:nlad)))
        END DO

        WRITE(Message,'(A,I0,A,ES13.6,A,ES13.6)') 'Foil sheet Nu ladder: order ', nlad, &
            ', nu_inf = ', nuinf, ', nu(0) = ', nuinf + SUM(rr(1:nlad))
        CALL Info('Circuits_Init', Message, Level=5)
        DO nlk = 1, nlad
          WRITE(Message,'(A,I0,A,ES13.6,A,ES13.6,A)') '  pole ', nlk, ': r = ', rr(nlk), &
              ', T = ', tt(nlk), ' s'
          CALL Info('Circuits_Init', Message, Level=5)
        END DO
      END IF
      RETURN
    END IF

    IF (.NOT. HavePhys) RETURN
    CALL SetFoilSheetHarmonicMaterial(CompParams, tfoil, ff, sgm, StackAlongAlpha, nSub)
!------------------------------------------------------------------------------
  END SUBROUTINE InitFoilSheetMaterial
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE InitFoilSheetComponent(Comp, CompParams, CompInd, ExtMaster)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: CompInd, ExtMaster
    INTEGER :: nfoils, nLayers
    REAL(KIND=dp) :: tfoil, sgm, elemH, tsub
    LOGICAL :: Found, FoundS, Varies, AutoCells, AutoSegments, AutoSublayers
    CHARACTER(LEN=MAX_NAME_LEN) :: str

    IF (CoordinateSystemDimension() /= 3) &
        CALL Fatal('Circuits_Init','Foil sheet coil type is implemented only in 3D!')

    Comp % nofturns = GetConstReal(CompParams, 'Number of Turns', Found)
    IF (.NOT. Found) CALL Fatal('Circuits_Init','Foil sheet: Number of Turns not found!')
    nfoils = NINT(Comp % nofturns)
    IF (nfoils < 1 .OR. ABS(Comp % nofturns - nfoils) > 1.0d-8) &
        CALL Fatal('Circuits_Init','Foil sheet: Number of Turns must be a positive integer!')

    ! Foils and flatwise flat wire stack along Alpha, edgewise flat wire along
    ! Beta. The default reproduces the foil layout, so existing inputs are
    ! untouched. The flat wire type defaults the same keyword to beta, which is
    ! why it is spelled out in both places rather than shared.
    str = GetString(CompParams, 'Stacking Direction', Found)
    IF (.NOT. Found) str = 'alpha'
    SELECT CASE (str)
    CASE ('alpha')
      Comp % StackAlongAlpha = .TRUE.
    CASE ('beta')
      Comp % StackAlongAlpha = .FALSE.
    CASE DEFAULT
      CALL Fatal('Circuits_Init','Foil sheet: Stacking Direction must be alpha or beta!')
    END SELECT
    CALL ListAddLogical(CompParams, 'Foil Sheet Stack Along Alpha', Comp % StackAlongAlpha)

    ! 0 asks the kernel to pick the layout: the cells from the stack skin depth,
    ! the segments from the mesh.
    Comp % nCells = GetInteger(CompParams, 'Sheet Cells', Found)
    IF (.NOT. Found) Comp % nCells = nfoils
    Comp % nSegments = GetInteger(CompParams, 'Sheet Segments', Found)
    IF (.NOT. Found) Comp % nSegments = 16

    IF (.NOT. ASSOCIATED(VariableGet(CurrentModel % Mesh % Variables, 'Alpha'))) &
        CALL Fatal('Circuits_Init','Foil sheet needs the direction field "Alpha"!')
    IF (.NOT. ASSOCIATED(VariableGet(CurrentModel % Mesh % Variables, 'Beta'))) &
        CALL Fatal('Circuits_Init','Foil sheet needs the direction field "Beta"!')

    ! 0 asks for the sub-layer count to be chosen from the skin depth; it needs
    ! the turn thickness, so it is resolved once the geometry is known.
    Comp % nSublayers = GetInteger(CompParams, 'Sheet Sublayers', Found)
    IF (.NOT. Found) Comp % nSublayers = 1
    AutoCells = Comp % nCells <= 0
    AutoSegments = Comp % nSegments <= 0
    AutoSublayers = Comp % nSublayers <= 0

    ! The block geometry is also what a missing 'Foil Thickness' is derived
    ! from, so measure it whenever anything is left to the kernel. This has to
    ! run before InitFoilSheetMaterial, which turns the thickness into the
    ! homogenization coefficients.
    IF (Comp % nCells <= 0 .OR. Comp % nSegments <= 0 .OR. Comp % nSublayers <= 0 .OR. &
        .NOT. ListCheckPresent(CompParams, 'Foil Thickness')) &
        CALL FoilSheetAutoLayout(Comp, CompParams, nfoils)

    IF (Comp % nCells < 1 .OR. MOD(nfoils, Comp % nCells) /= 0) &
        CALL Fatal('Circuits_Init','Foil sheet: Number of Turns must be divisible by Sheet Cells!')
    Comp % foilsPerCell = nfoils / Comp % nCells

    IF (Comp % nSegments < 1) &
        CALL Fatal('Circuits_Init','Foil sheet: Sheet Segments must be positive!')

    IF (Comp % nSublayers <= 0) THEN
      IF (Comp % foilsPerCell > 1) THEN
        ! The copper only bands of a sub-layered cell are the conductor of ONE
        ! turn: they sit in the central fill factor of the cell and are spaced
        ! t/m. A cell that lumps several turns has that copper in several
        ! separate turns instead, with insulation between them, so the bands
        ! would be laid over the wrong geometry.
        Comp % nSublayers = 1
        CALL Info('Circuits_Init', &
            'Foil sheet: cells lump several turns, sub-layers off', Level=3)
      ELSE
        tfoil = GetConstReal(CompParams, 'Foil Thickness', Found)
        sgm = FoilSheetBlockConductivity(CompParams, FoundS, Varies)
        IF (Found .AND. FoundS) THEN
          elemH = GetConstReal(CompParams, 'Foil Sheet Element Size', Found)
          IF (.NOT. Found) elemH = 0._dp
          Comp % nSublayers = FoilSheetAutoSublayers(tfoil, sgm, elemH, Comp % StackAlongAlpha)
        ELSE
          ! No t/delta without both. One layer per turn needs neither when
          ! 'Sigma 33' is given explicitly, and without it the run stops later
          ! on the missing sheet material, so automatic mode does not stop here.
          Comp % nSublayers = 1
          CALL Info('Circuits_Init', 'Foil sheet: "Sheet Sublayers = 0" without the turn '// &
              'thickness or an evaluable "Sheet Conductivity", one layer per turn', Level=3)
        END IF
      END IF
    END IF
    IF (Comp % nSublayers < 1) &
        CALL Fatal('Circuits_Init','Foil sheet: Sheet Sublayers must be positive!')
    IF (AutoCells .OR. AutoSegments .OR. AutoSublayers) THEN
      CALL FoilSheetFitPieceBuffer(Comp, CompParams, nfoils, AutoCells, AutoSegments, AutoSublayers)
      Comp % foilsPerCell = nfoils / Comp % nCells
    END IF
    IF (Comp % nSublayers > 1 .AND. Comp % foilsPerCell > 1) &
        CALL Fatal('Circuits_Init','Foil sheet: cells lump several turns, sub-layers off; '// &
            'raise "Sheet Cells" to one cell per turn or set "Sheet Sublayers = 1"!')
    CALL ListAddInteger(CompParams, 'Foil Sheet Sublayers', Comp % nSublayers)

    Comp % FillFactor = GetConstReal(CompParams, 'Fill Factor', Found)
    IF (.NOT. Found) Comp % FillFactor = 1._dp
    IF (Comp % nSublayers > 1 .AND. (Comp % FillFactor <= 0._dp .OR. Comp % FillFactor > 1._dp)) &
        CALL Fatal('Circuits_Init', &
            'Foil sheet: "Sheet Sublayers" > 1 needs "Fill Factor" in (0,1]!')

    CALL InitFoilSheetMaterial(CompParams, Comp % StackAlongAlpha, Comp % nSublayers)

    ! Sub-layers subdivide the stack further but stay one conductor: they share
    ! the voltage dof and the current constraint of their turn cell, so only the
    ! strand dofs multiply.
    nLayers = Comp % nCells * Comp % nSublayers

    ! dofs: V, V_1..V_nCells, then one current dof per (sub-layer, segment)
    Comp % ivar % dofs = 1
    Comp % ivar % pdofs = 0
    Comp % vvar % dofs = 1 + Comp % nCells + nLayers * Comp % nSegments
    Comp % vvar % pdofs = Comp % nCells + nLayers * Comp % nSegments

    Comp % coilthickness = 1._dp

    Comp % ElArea = GetConstReal(CompParams, 'Electrode Area', Found)
    IF (.NOT. Found) THEN
      CALL ComputeElectrodeArea(Comp, CompParams, ExtMaster)
      WRITE(Message,'(A,ES12.5)') 'Component '//I2S(CompInd)//' "Electrode Area" is ',Comp % ElArea
      CALL Info('Circuits_Init',Message,Level=10)
    END IF
    Comp % N_j = Comp % nofturns / Comp % ElArea

    IF (ALLOCATED(Comp % StrandWeight)) DEALLOCATE(Comp % StrandWeight)
    ALLOCATE(Comp % StrandWeight(nLayers * Comp % nSegments))
    Comp % StrandWeight = 0._dp
    IF (ALLOCATED(Comp % StrandResWeight)) DEALLOCATE(Comp % StrandResWeight)
    ALLOCATE(Comp % StrandResWeight(nLayers * Comp % nSegments))
    Comp % StrandResWeight = 0._dp

    ! Scale of the strand dofs: with c_kj = SigmaRef * y_kj the unknown y_kj is a
    ! voltage (y_kj = f V_k at DC), so the circuit block is as well conditioned
    ! as the flat wire one. Without it the strand dofs are sigma times larger
    ! than the cell voltages and the coupled solve stagnates around 1e-6.
    ! The DC sheet conductivity scales the strand dofs. In transient it comes
    ! from the physics keywords; 'Sigma 33' is not read there.
    Comp % SigmaRef = GetConstReal(CompParams, 'Foil Sheet Sigma DC', Found)
    IF (.NOT. Found) Comp % SigmaRef = GetConstReal(CompParams, 'Sigma 33', Found)
    IF (.NOT. Found .OR. Comp % SigmaRef <= 0._dp) Comp % SigmaRef = 1._dp
    CALL ListAddConstReal(CompParams, 'Foil Sheet Sigma Ref', Comp % SigmaRef)

    CALL ComputeFoilSheetSign(Comp, CompParams)

    CALL ListAddInteger(CompParams, 'Foil Sheet Cells', Comp % nCells)
    CALL ListAddInteger(CompParams, 'Foil Sheet Segments', Comp % nSegments)
    CALL ListAddInteger(CompParams, 'Foil Sheet Foils Per Cell', Comp % foilsPerCell)

    WRITE(Message,'(A,I0,A,I0,A,I0,A,I0,A)') 'Component '//I2S(Comp % ComponentId)//' foil sheet: ', &
        Comp % nCells,' cells x ',Comp % nSublayers,' sub-layers x ',Comp % nSegments, &
        ' segments (',Comp % foilsPerCell,' turns per cell)'
    CALL Info('Circuits_Init',Message,Level=6)

    ! A sub-layer thinner than an element is still integrated exactly, because
    ! FoilSheetPieces clips it, but the field it drives cannot be resolved that
    ! finely. Say so rather than let it look like a converged layout.
    elemH = GetConstReal(CompParams, 'Foil Sheet Element Size', Found)
    IF (Found .AND. elemH > 0._dp) THEN
      tsub = GetConstReal(CompParams, 'Foil Sheet Stack Extent', Found) / MAX(1, nLayers)
      IF (Found .AND. tsub < elemH) THEN
        WRITE(Message,'(A,ES10.3,A,ES10.3,A)') 'Foil sheet sub-layer pitch ', tsub, &
            ' m is below the mean element size ', elemH, &
            ' m: the strand currents resolve the turn, the field does not'
        CALL Info('Circuits_Init', Message, Level=4)
      END IF
    END IF
    IF (Comp % StackAlongAlpha) THEN
      CALL Info('Circuits_Init','Component '//I2S(CompInd)//' foil sheet stacks along Alpha',Level=6)
    ELSE
      CALL Info('Circuits_Init','Component '//I2S(CompInd)//' foil sheet stacks along Beta',Level=6)
    END IF
!------------------------------------------------------------------------------
  END SUBROUTINE InitFoilSheetComponent
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Block extents and mean element size of one foil sheet component: the
!> stacking and across fields run from 0 to 1 over the block, so the extents
!> are the inverses of the mean magnitudes of their gradients; the element size
!> is the mean of the elements' V^(1/3). Reduced over the partitions.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetMeasureBlock(CompParams, StackAlongAlpha, blkT, blkH, elemH, nel)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    LOGICAL :: StackAlongAlpha
    REAL(KIND=dp) :: blkT, blkH, elemH
    INTEGER :: nel

    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), sStack(:), sAcross(:)
    REAL(KIND=dp) :: detJ, ga(3), gb(3), wgp, vol, sga, sgb, sh, ve
    INTEGER :: e, n, gp, nmax
    LOGICAL :: stat

    nmax = CurrentModel % Mesh % MaxElementNodes
    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), sStack(nmax), sAcross(nmax))
    vol = 0._dp; sga = 0._dp; sgb = 0._dp; sh = 0._dp; nel = 0

    DO e = 1, GetNOFActive()
      Element => GetActiveElement(e)
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      n = GetElementNOFNodes(Element)
      CALL GetElementNodes(Nodes, Element)
      CALL GetFlatWireLocalFields(StackAlongAlpha, Element, n, sStack, sAcross)
      IP = GaussPoints(Element)
      ve = 0._dp
      DO gp = 1, IP % n
        stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
            detJ, Basis, dBasisdx)
        wgp = IP % s(gp) * detJ
        ga = MATMUL(sStack(1:n), dBasisdx(1:n,:))
        gb = MATMUL(sAcross(1:n), dBasisdx(1:n,:))
        sga = sga + wgp * SQRT(SUM(ga*ga))
        sgb = sgb + wgp * SQRT(SUM(gb*gb))
        ve = ve + wgp
      END DO
      vol = vol + ve
      sh = sh + ve**(1._dp/3._dp)
      nel = nel + 1
    END DO

    vol = ParallelReduction(vol)
    sga = ParallelReduction(sga)
    sgb = ParallelReduction(sgb)
    sh  = ParallelReduction(sh)
    nel = ParallelReduction(nel)

    IF (vol <= 0._dp .OR. sga <= 0._dp .OR. sgb <= 0._dp .OR. nel < 1) &
        CALL Fatal('Circuits_Init','Foil sheet automatic layout: the coil block is empty!')

    blkT = vol / sga
    blkH = vol / sgb
    elemH = sh / nel

    DEALLOCATE(Basis, dBasisdx, sStack, sAcross)
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetMeasureBlock
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Automatic 'Sheet Segments': about one strand per mean element size across
!> the turn, 4 to 40.
!------------------------------------------------------------------------------
  FUNCTION FoilSheetAutoSegments(blkH, elemH) RESULT(nSeg)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    REAL(KIND=dp) :: blkH, elemH
    INTEGER :: nSeg

    nSeg = MIN(40, MAX(4, NINT(blkH / elemH)))
!------------------------------------------------------------------------------
  END FUNCTION FoilSheetAutoSegments
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Orientation of the Euler potential strand direction: grad(stack) x
!> grad(across) points along grad(W) or against it depending on how Alpha and
!> Beta are laid out and on which of the two is the stacking direction, so fix
!> the sign once per component from int grad(W) . (gStack x gAcross) dV.
!------------------------------------------------------------------------------
!> Choose the strand layout for 'Sheet Cells' or 'Sheet Segments' given as 0,
!> and derive a missing 'Foil Thickness'. The SIF writer knows the coil but not
!> the element size, while the kernel can measure both: the stacking and across
!> fields run from 0 to 1 over the block, so the block extents are the inverses
!> of the mean magnitudes of their gradients, and the mean element size is the
!> mean of the elements' V^(1/3) (about half the element extent across the stack
!> on tet meshes). The cells are one per turn above 0 Hz within a strand budget,
!> not sized by the mesh (FoilSheetAutoCells, DEV-1545, DEV-1554): the strand
!> clipping integrates a cell of any thickness exactly, and lumped turns lose the
!> gap fringing loss.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetAutoLayout(Comp, CompParams, nfoils)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: nfoils

    REAL(KIND=dp) :: blkT, blkH, elemH, ff, tfoil
    INTEGER :: nel
    LOGICAL :: Found

    CALL FoilSheetMeasureBlock(CompParams, Comp % StackAlongAlpha, blkT, blkH, elemH, nel)

    ! V_e^(1/3) is about half a tetrahedron's edge length, so one strand per
    ! V_e^(1/3) is about half an element edge. Strands narrower than an element
    ! are legitimate: FoilSheetPieces clips them exactly, so each still carries
    ! its own volume and its own current. Resolving the across direction matters
    ! for an edgewise flat wire, whose across direction is the wide side of the
    ! turn and carries the current crowding into the inner edge; for a foil
    ! stack, which has no such gradient across the width, it is nearly free.
    IF (Comp % nSegments <= 0) Comp % nSegments = FoilSheetAutoSegments(blkH, elemH)

    ! 'Foil Thickness' is optional: a winding that gives its fill factor and its
    ! turn count already fixes the conductor thickness through the stack extent,
    ! t = ff * L_stack / N. An explicit keyword always wins.
    IF (.NOT. ListCheckPresent(CompParams, 'Foil Thickness')) THEN
      ff = GetConstReal(CompParams, 'Fill Factor', Found)
      IF (Found .AND. ff > 0._dp) THEN
        tfoil = ff * blkT / nfoils
        CALL ListAddConstReal(CompParams, 'Foil Thickness', tfoil)
        WRITE(Message,'(A,ES12.5,A,ES11.4,A,F7.4,A,I0)') &
            'Foil sheet derived "Foil Thickness" = ', tfoil, ' m from stack extent ', blkT, &
            ', fill factor ', ff, ', turns ', nfoils
        CALL Info('Circuits_Init', Message, Level=3)
      END IF
    END IF

    CALL ListAddConstReal(CompParams, 'Foil Sheet Stack Extent', blkT)
    CALL ListAddConstReal(CompParams, 'Foil Sheet Element Size', elemH)
    WRITE(Message,'(A,ES11.4,A,ES11.4,A,ES11.4)') 'Foil sheet block: stack extent ', blkT, &
        ', across extent ', blkH, ', mean element size ', elemH
    CALL Info('Circuits_Init', Message, Level=3)
    IF (Comp % nCells <= 0) Comp % nCells = FoilSheetAutoCells(CompParams, nfoils, blkT, Comp % nSegments)
    WRITE(Message,'(A,I0,A,I0,A,I0,A)') 'Foil sheet automatic layout: Sheet Cells = ', &
        Comp % nCells, ', Sheet Segments = ', Comp % nSegments, ' (', nel, ' block elements)'
    CALL Info('Circuits_Init', Message, Level=3)
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetAutoLayout
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Keep an automatic layout inside the strand piece buffer. The cells no longer
!> follow the element size, so a coarse element can straddle many strands, and
!> FoilSheetPieces is fatal past MaxFoilSheetPieces pieces of one element. The
!> pieces of a linear tet are bounded by the strands its nodal stack and across
!> coordinates span, times the sub-layers, plus with sub-layers the two
!> insulation margins per cell that the post processing adds; those of a wedge
!> by the sum over its three virtual tetrahedra (FoilSheetWedgeTets), whose
!> pieces share one buffer. While the largest
!> bound is over the buffer, give up what costs the least accuracy first:
!> automatic sub-layers, then half of the automatic segments (not below 4), then
!> the automatic cells to the next smaller divisor of N. Explicit keywords are
!> never altered; the Fatal stays for those.
!------------------------------------------------------------------------------
  SUBROUTINE FoilSheetFitPieceBuffer(Comp, CompParams, nfoils, AutoCells, AutoSegments, &
      AutoSublayers)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: nfoils
    LOGICAL :: AutoCells, AutoSegments, AutoSublayers

    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), ALLOCATABLE :: sStack(:), sAcross(:), sRange(:,:)
    INTEGER, ALLOCATABLE :: Owner(:)
    INTEGER :: e, n, nmax, ntet, nel, bound, bound0, c0, s0, l0, Tv(4,3), s

    nmax = CurrentModel % Mesh % MaxElementNodes
    ALLOCATE(sStack(nmax), sAcross(nmax), sRange(4, MAX(1, 3*GetNOFActive())), &
        Owner(MAX(1, 3*GetNOFActive())))
    ntet = 0
    nel = 0
    DO e = 1, GetNOFActive()
      Element => GetActiveElement(e)
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      nel = nel + 1
      n = GetElementNOFNodes(Element)
      IF (n == 6 .AND. Element % TYPE % ElementCode == 706) THEN
        CALL GetFlatWireLocalFields(Comp % StackAlongAlpha, Element, n, sStack, sAcross)
        CALL FoilSheetWedgeTets(Element, Tv)
        DO s = 1, 3
          ntet = ntet + 1
          Owner(ntet) = e
          sRange(:,ntet) = [MINVAL(sStack(Tv(:,s))), MAXVAL(sStack(Tv(:,s))), &
              MINVAL(sAcross(Tv(:,s))), MAXVAL(sAcross(Tv(:,s)))]
        END DO
        CYCLE
      END IF
      IF (n /= 4 .OR. Element % TYPE % ElementCode /= 504) CYCLE
      CALL GetFlatWireLocalFields(Comp % StackAlongAlpha, Element, n, sStack, sAcross)
      ntet = ntet + 1
      Owner(ntet) = e
      sRange(:,ntet) = [MINVAL(sStack(1:4)), MAXVAL(sStack(1:4)), &
          MINVAL(sAcross(1:4)), MAXVAL(sAcross(1:4))]
    END DO
    nel = ParallelReduction(nel)

    c0 = Comp % nCells; s0 = Comp % nSegments; l0 = Comp % nSublayers
    bound0 = MaxPieces()
    bound = bound0
    DO WHILE (bound > MaxFoilSheetPieces)
      IF (AutoSublayers .AND. Comp % nSublayers > 1) THEN
        Comp % nSublayers = 1
      ELSE IF (AutoSegments .AND. Comp % nSegments > 4) THEN
        Comp % nSegments = MAX(4, Comp % nSegments / 2)
      ELSE IF (AutoCells .AND. Comp % nCells > 1 .AND. Comp % nSublayers == 1) THEN
        Comp % nCells = Comp % nCells - 1
        DO WHILE (MOD(nfoils, Comp % nCells) /= 0)
          Comp % nCells = Comp % nCells - 1
        END DO
      ELSE
        EXIT
      END IF
      bound = MaxPieces()
    END DO
    DEALLOCATE(sStack, sAcross, sRange, Owner)

    IF (Comp % nCells == c0 .AND. Comp % nSegments == s0 .AND. Comp % nSublayers == l0) RETURN
    WRITE(Message,'(A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0)') &
        'Foil sheet automatic layout lowered from ', c0, ' x ', l0, ' x ', s0, ' to ', &
        Comp % nCells, ' x ', Comp % nSublayers, ' x ', Comp % nSegments, &
        ' (cells x sub-layers x segments): an element straddled up to ', bound0, &
        ' strand pieces, the buffer holds ', MaxFoilSheetPieces
    CALL Warn('Circuits_Init', Message)
    WRITE(Message,'(A,I0,A,I0,A,I0,A)') 'Foil sheet automatic layout: Sheet Cells = ', &
        Comp % nCells, ', Sheet Segments = ', Comp % nSegments, ' (', nel, ' block elements)'
    CALL Info('Circuits_Init', Message, Level=3)

  CONTAINS

    FUNCTION MaxPieces() RESULT(np)
      INTEGER :: np, i, k1, k2, j1, j2, nelem

      np = 0
      nelem = 0
      DO i = 1, ntet
        CALL FoilSheetStrand(Comp % nCells, Comp % nSegments, sRange(1,i), sRange(3,i), k1, j1)
        CALL FoilSheetStrand(Comp % nCells, Comp % nSegments, sRange(2,i), sRange(4,i), k2, j2)
        IF (i > 1) THEN
          IF (Owner(i) /= Owner(i-1)) nelem = 0
        END IF
        IF (Comp % nSublayers > 1) THEN
          nelem = nelem + (k2-k1+1) * (Comp % nSublayers * (j2-j1+1) + 2)
        ELSE
          nelem = nelem + (k2-k1+1) * (j2-j1+1)
        END IF
        np = MAX(np, nelem)
      END DO
      np = ParallelReduction(np, 2)
    END FUNCTION MaxPieces
!------------------------------------------------------------------------------
  END SUBROUTINE FoilSheetFitPieceBuffer
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Ends of the Alpha and Beta values over a sheet winding (flat wire or foil
!> sheet), read as GetFlatWireLocalFields reads them and published as
!> 'Foil Sheet Alpha Range' and 'Foil Sheet Beta Range' for it, which maps the
!> winding onto 0..1 with them. Touching
!> windings are numbered as a chain, winding k spanning k-1..k of Alpha (or of
!> Beta) so that the face they share has one value; a single winding spans 0..1
!> and keeps its values. Every partition must call this for every such component.
!------------------------------------------------------------------------------
  SUBROUTINE SetSheetFieldRanges(CompId, CompParams)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    INTEGER :: CompId
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp), ALLOCATABLE :: Vloc(:)
    REAL(KIND=dp) :: Raw(2), Ends(2,1)
    INTEGER :: e, n, f, k
    CHARACTER(LEN=5), PARAMETER :: FieldName(2) = ['Alpha', 'Beta ']
!------------------------------------------------------------------------------

    ALLOCATE(Vloc(CurrentModel % Mesh % MaxElementNodes))
    DO f = 1, 2
      Raw = [HUGE(1._dp), -HUGE(1._dp)]
      DO e = 1, GetNOFActive()
        Element => GetActiveElement(e)
        IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
        n = GetElementNOFNodes(Element)
        CALL GetDirectionLocalField(Vloc, TRIM(FieldName(f)), Element)
        Raw(1) = MIN(Raw(1), MINVAL(Vloc(1:n)))
        Raw(2) = MAX(Raw(2), MAXVAL(Vloc(1:n)))
      END DO
      Raw(1) = ParallelReduction(Raw(1), 1)
      Raw(2) = ParallelReduction(Raw(2), 2)

      ! The zero added keeps a snapped -0 out of the map.
      Ends(:,1) = Raw
      DO k = 1, 2
        IF (ABS(Ends(k,1) - ANINT(Ends(k,1))) <= SHEET_FIELD_END_SNAP) &
            Ends(k,1) = ANINT(Ends(k,1)) + 0._dp
      END DO

      WRITE(Message,'(A,ES14.7,A,ES14.7,A,ES14.7,A,ES14.7,A)') 'Component '// &
          I2S(CompId)//' '//TRIM(FieldName(f))//' spans ', Ends(1,1), &
          ' .. ', Ends(2,1), ' (nodal ', Raw(1), ' .. ', Raw(2), ')'
      CALL Info('Circuits_Init', Message, Level=5)
      IF (.NOT. (Ends(2,1) - Ends(1,1) >= SHEET_FIELD_MIN_SPAN)) THEN
        CALL Fatal('Circuits_Init', 'Component '//I2S(CompId)// &
            ': the direction field "'//TRIM(FieldName(f))//'" is missing or constant '// &
            'over the winding. '//TRIM(Message))
      END IF
      CALL ListAddConstRealArray(CompParams, 'Foil Sheet '//TRIM(FieldName(f))//' Range', &
          2, 1, Ends)
    END DO
    DEALLOCATE(Vloc)
!------------------------------------------------------------------------------
  END SUBROUTINE SetSheetFieldRanges
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Mean circulation of a closed coil's direction field over its current loops.
! With t = grad(Alpha) x grad(Beta) the volume integral of u.t is the
! double integral of the loop circulation of u over (Alpha, Beta), both of which
! span [0,1], so it is the mean circulation: exactly 1 for the electrode
! potential W of an open coil. The CoilSolver cut potential of a closed coil is
! not: its Dirichlet cut pins every node of the element layer it crosses, so the
! potential ramps over the loop minus that layer and the field is too large by
! that angular fraction. Measure it once and let GetCoilWBase divide it out.
!------------------------------------------------------------------------------
  SUBROUTINE ComputeCoilCirculation(CompParams, CompInd)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: CompInd
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), Wloc(:), Aloc(:), Bloc(:)
    REAL(KIND=dp) :: detJ, gw(3), ga(3), gb(3), tv(3), circ
    INTEGER :: e, n, gp, nmax
    LOGICAL :: stat
    REAL(KIND=dp), PARAMETER :: MinCirculation = 0.5_dp, MaxCirculation = 2.0_dp
!------------------------------------------------------------------------------

    ! Measuring it again on the already normalized field would just return 1.
    IF (ListCheckPresent(CompParams, 'Coil Circulation')) RETURN

    nmax = CurrentModel % Mesh % MaxElementNodes
    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), Wloc(nmax), Aloc(nmax), Bloc(nmax))

    circ = 0._dp
    DO e = 1, GetNOFActive()
      Element => GetActiveElement(e)
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      n = GetElementNOFNodes(Element)
      CALL GetElementNodes(Nodes, Element)
      CALL GetCoilWBase(Element, n, CompParams, Wloc)
      ! Mapped onto 0..1, so that a winding of a touching chain gives its mean too.
      CALL GetFlatWireLocalFields(.TRUE., Element, n, Aloc, Bloc)
      IP = GaussPoints(Element)
      DO gp = 1, IP % n
        stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
            detJ, Basis, dBasisdx)
        gw = MATMUL(Wloc(1:n), dBasisdx(1:n,:))
        ga = MATMUL(Aloc(1:n), dBasisdx(1:n,:))
        gb = MATMUL(Bloc(1:n), dBasisdx(1:n,:))
        tv = CrossProduct(ga, gb)
        circ = circ + IP % s(gp) * detJ * SUM(gw*tv)
      END DO
    END DO

    ! The sign is the coil's winding sense, which ComputeFoilSheetSign owns.
    circ = ABS(ParallelReduction(circ))

    WRITE(Message,'(A,ES13.6)') 'Component '//I2S(CompInd)// &
        ' closed coil mean circulation: ', circ
    CALL Info('Circuits_Init', Message, Level=5)

    IF (circ < MinCirculation .OR. circ > MaxCirculation) THEN
      WRITE(Message,'(A,ES13.6,A)') 'Component '//I2S(CompInd)// &
          ' closed coil circulation is ', circ, ', expected near 1. The CoilSolver '// &
          'cut potential is not a valid direction field: check "Coil Normal", '// &
          '"Coil Center" and that the coil really is a closed loop.'
      CALL Fatal('Circuits_Init', Message)
    END IF

    CALL ListAddConstReal(CompParams, 'Coil Circulation', circ)

    DEALLOCATE(Basis, dBasisdx, Wloc, Aloc, Bloc)
!------------------------------------------------------------------------------
  END SUBROUTINE ComputeCoilCirculation
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Check, and only check, the current of a closed stranded coil (DEV-1708).
!
! A closed coil has no electrodes, so the direction field w of a closed stranded
! coil is as a rule the CoilSolver's current "CoilCurrent e". The CoilSolver
! gets it by cutting the loop with half planes around "Coil Normal" through the
! coil center. With a wrong normal a cut no longer crosses the conductor and w
! is no current round the loop, but the stranded assembly takes any field, so
! the coil solved without a word with a wrong result. Before: no check for a
! closed stranded coil. The measured cases are in README-TRAFOLO.md.
!
! Measure. The stranded source per ampere is J = N_j w, N_j = Coil Thickness *
! Number of Turns / Electrode Area. The CoilSolver solves two cut potentials,
! CoilPot and CoilPotB, cut at different places. Unscaled, each is pinned to
! exactly 1 and 0 on the two sides of its cut, the element layer that holds
! nodes of both, and runs from 0 to 1 round the loop. Off that layer
!   T = int N_j w . grad(cut potential) dV / Number of Turns
! is, by parts, the current of N_j w through the cut, per turn: the ampere-
! turns per turn through that cut. Both cuts must give T near 1, the same way
! round. Off its cut layer a valid cut potential is smooth: an element there
! across which it changes by half the loop or more as a rule means that it
! jumps where it is not pinned, as when a cut runs along the conductor, and
! such an element would bring its jump into T. The coil then stops as well.
!
! Limits of that jump rule. It also stops a valid coil when one element off
! the cuts holds half or more of the loop's potential drop: about four
! elements round the loop or fewer, or a strongly graded mesh (off-cut
! resistances 3:1:1 give 0, 0.6, 0.8, 1). Two measured invalid coils with T
! inside the window stop on it alone: the TEAM7 coil in the TRAFOLO pipeline
! with the normal 60 degrees off (T 1.027 / 1.015, R -0.55 %, X -1.5 %, 17
! elements) and a square loop, 90 degrees off with the conductivity fix off,
! by a small margin (0.516 against 0.5). Another invalid shape may pass it.
!
! Assumptions: w divergence free and tangential to the coil surface ("Fix
! Input Current Density" makes it so in the weak sense), and each cut crosses
! the conductor once ("Single Coil Cut" keeps one crossing). With k crossings
! T is the signed sum of k fluxes, about k for a valid coil, and the check
! stops on it with its own message (only when no jump was found first): the
! area check assumes one crossing. The window is on the magnitudes with both
! values of the same sign: a reversed normal gives both near -1 and passes.
!
! What it judges: a 3D component with turns whose W vector is the CoilSolver's
! current ("CoilCurrent" or "CoilCurrent e"). Any other component (2D, no
! turns, a W potential, a W vector of its own) is skipped with an Info line. When it is the
! CoilSolver's current but the CoilSolver left no closed cut data, it stops.
!
! Nothing is changed: no field, no N_j, no area and no "Coil Circulation".
!------------------------------------------------------------------------------
  SUBROUTINE CheckClosedStrandedCurrent(Comp, CompParams)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(Variable_t), POINTER :: CutPot, CutPotA, CutPotB
    TYPE(VariableHandle_t) :: Wvec_h
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), Cut(:,:)
    REAL(KIND=dp) :: detJ, w(3), Mult(2), MultMax, MultMin, Flux(2), CutTurns(2), Crossings, &
        Span, MaxSpan, Jumps
    INTEGER :: t, n, gp, b, nmax, k
    LOGICAL :: stat, Found, UseWvec, Parallel, OnCut(2), Valid, JumpHere
    CHARACTER(LEN=MAX_NAME_LEN) :: WName, Who, RawName
    CHARACTER(*), PARAMETER :: Caller = 'Circuits_Init'
    CHARACTER(*), PARAMETER :: MultName(2) = [ CHARACTER(32) :: &
        'Coil Potential Multiplier', 'Coil Potential Multiplier B' ]
    ! The CoilSolver sets the nodes of its cut to exactly 0 and 1 before it
    ! scales them (UpdateDirichletDof); undoing the scaling adds round-off only
    ! (at most 7e-12 seen). A node off the cut lies strictly between, by a share
    ! of the loop (at least 2e-3 seen). 1e-6 leaves five orders to the first and
    ! three to the second: a missed pin would turn the real cut into a "jump"
    ! and stop a valid coil, the worse error. The cut layer is known by its
    ! pinned nodes, not by the spread of the values over an element, which a
    ! coarse element off the cut can have too.
    REAL(KIND=dp), PARAMETER :: PinnedTol = 1.0e-6_dp
    ! Off the cut layer a smooth cut potential changes over an element by about
    ! the element's share of the loop (1/3 on a ring of 4 hexahedra round). Half
    ! the loop or more there is as a rule a jump the CoilSolver did not pin, or
    ! else a mesh too coarse round the loop (see the limits above).
    REAL(KIND=dp), PARAMETER :: JumpSpan = 0.5_dp
    REAL(KIND=dp), PARAMETER :: MinTurns = 0.85_dp, MaxTurns = 1.15_dp
!------------------------------------------------------------------------------

    Mesh => CurrentModel % Mesh
    Who = 'Component '//I2S(Comp % ComponentId)

    ! Only what the check can judge. The 2D stranded assembly has its own
    ! direction, and a W vector not from the CoilSolver owes nothing to its cuts.
    IF (CoordinateSystemDimension() /= 3) THEN
      CALL Info(Caller, TRIM(Who)//' closed stranded coil not checked: 2D', Level=5)
      RETURN
    END IF
    ! No turns: nothing flows, and T would be 0/0.
    IF (Comp % nofturns == 0._dp .OR. Comp % N_j == 0._dp) THEN
      CALL Info(Caller, TRIM(Who)//' closed stranded coil not checked: no turns', Level=5)
      RETURN
    END IF
    CALL GetStrandedDirectionField(CompParams, UseWvec, RawName)
    k = StringToLowerCase(WName, RawName, .TRUE.)
    IF (.NOT. UseWvec .OR. (WName /= 'coilcurrent' .AND. WName /= 'coilcurrent e')) THEN
      CALL Info(Caller, TRIM(Who)//' closed stranded coil not checked: its direction field '// &
          'is not the CoilSolver current "CoilCurrent e"', Level=5)
      RETURN
    END IF

    ! The CoilSolver stores the multipliers only on a partition that holds the
    ! coil, all of them the same value; reducing hands it to every partition
    ! (as in ComputeClosedMassiveCirculation).
    DO b = 1, 2
      Mult(b) = ListGetConstReal(CompParams, MultName(b), Found)
      IF (.NOT. Found) Mult(b) = 0._dp
      IF (ParEnv % PEs > 1) THEN
        MultMax = ParallelReduction(Mult(b), 2)
        MultMin = ParallelReduction(Mult(b), 1)
        Mult(b) = MERGE(MultMax, MultMin, ABS(MultMax) >= ABS(MultMin))
      END IF
    END DO
    CutPotA => VariableGet(Mesh % Variables, 'CoilPot')
    CutPotB => VariableGet(Mesh % Variables, 'CoilPotB')
    IF (ANY(Mult == 0._dp) .OR. .NOT. (ASSOCIATED(CutPotA) .AND. ASSOCIATED(CutPotB))) &
        CALL Fatal(Caller, TRIM(Who)//' is a closed stranded coil along the CoilSolver '// &
        'current, but the CoilSolver left no closed cuts for it: is "Coil Closed" on the '// &
        'CoilSolver and the coil body in its equation?')

    CALL ListInitElementVariable(Wvec_h, WName, Found = Found)
    IF (.NOT. Found) CALL Fatal(Caller, TRIM(Who)//': W vector "'//TRIM(WName)//'" not found')

    ! Summed over this partition's elements: reduced only when the mesh really is
    ! split, see CircuitsPartitionedMesh().
    Parallel = CircuitsPartitionedMesh()

    nmax = MAX(Mesh % MaxElementNodes, Mesh % MaxElementDOFs)
    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), Cut(nmax,2))

    Flux = 0._dp
    MaxSpan = 0._dp
    Jumps = 0._dp
    DO t = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      ! A halo copy of an element of another partition is summed there.
      IF (Parallel) THEN
        IF (Element % PartIndex /= ParEnv % MyPE) CYCLE
      END IF
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      n = Element % TYPE % NumberOfNodes

      ! Each cut potential unscaled, and whether this element is in its cut:
      ! a node pinned to 0 and a node pinned to 1. An element that jumps in
      ! both potentials counts once.
      JumpHere = .FALSE.
      DO b = 1, 2
        CutPot => CutPotA
        IF (b == 2) CutPot => CutPotB
        IF (ANY(CutPot % Perm(Element % NodeIndexes(1:n)) == 0)) CALL Fatal(Caller, &
            TRIM(Who)//': the CoilSolver is not active on all of the coil')
        Cut(1:n,b) = CutPot % Values(CutPot % Perm(Element % NodeIndexes(1:n))) / Mult(b)
        OnCut(b) = ANY(ABS(Cut(1:n,b)) <= PinnedTol) .AND. ANY(ABS(Cut(1:n,b) - 1._dp) <= PinnedTol)
        IF (.NOT. OnCut(b)) THEN
          Span = MAXVAL(Cut(1:n,b)) - MINVAL(Cut(1:n,b))
          MaxSpan = MAX(MaxSpan, Span)
          IF (Span >= JumpSpan) JumpHere = .TRUE.
        END IF
      END DO
      IF (JumpHere) Jumps = Jumps + 1
      IF (ALL(OnCut)) CYCLE

      CALL GetElementNodes(Nodes, UElement = Element)
      IP = GaussPoints(Element)
      DO gp = 1, IP % n
        stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
            detJ, Basis, dBasisdx)
        w = ListGetElementVectorSolution(Wvec_h, Basis, Element, dofs = 3)
        DO b = 1, 2
          IF (.NOT. OnCut(b)) Flux(b) = Flux(b) + IP % s(gp) * detJ * &
              SUM(w * MATMUL(Cut(1:n,b), dBasisdx(1:n,:)))
        END DO
      END DO
    END DO
    DEALLOCATE(Basis, dBasisdx, Cut)

    IF (Parallel) THEN
      DO b = 1, 2
        Flux(b) = ParallelReduction(Flux(b))
      END DO
    END IF
    CutTurns = Flux * Comp % N_j / Comp % nofturns
    IF (Parallel) THEN
      MaxSpan = ParallelReduction(MaxSpan, 2)
      Jumps = ParallelReduction(Jumps)
    END IF

    WRITE(Message,'(A,2ES14.6,A,F6.3)') TRIM(Who)// &
        ' closed stranded coil ampere-turns per turn through the two cuts: ', CutTurns, &
        ', largest change of a cut potential over an element off its cut: ', MaxSpan
    CALL Info(Caller, Message, Level=5)

    ! Both the same way round, both near 1, no unpinned jump. Written so that a
    ! NaN fails too.
    Valid = CutTurns(1) * CutTurns(2) > 0._dp .AND. ALL(ABS(CutTurns) >= MinTurns) .AND. &
        ALL(ABS(CutTurns) <= MaxTurns) .AND. Jumps == 0._dp
    IF (Valid) RETURN

    IF (Jumps > 0._dp) THEN
      WRITE(Message,'(A,ES11.4,A,ES11.4,A,I0,A)') TRIM(Who)//' closed stranded coil carries ', &
          CutTurns(1), ' and ', CutTurns(2), ' ampere-turns per turn through the two CoilSolver '// &
          'cuts, expected near 1, and its cut potentials change by half the loop or more over ', &
          NINT(Jumps), ' elements away from their cuts. Either the cuts do not cross the coil '// &
          'cleanly (check "Coil Normal", "Coil Center" and that the coil is a closed loop) '// &
          'or one element away from the cuts holds half or more of the loop''s potential '// &
          'drop (a coil mesh too coarse or too strongly graded round the loop).'
      CALL Fatal(Caller, Message)
    END IF

    ! Both near the same whole number k > 1: likely k crossings of each cut.
    Crossings = ANINT(ABS(CutTurns(1)))
    IF (Crossings >= 2._dp .AND. CutTurns(1) * CutTurns(2) > 0._dp .AND. &
        ALL(ABS(CutTurns) >= MinTurns * Crossings) .AND. ALL(ABS(CutTurns) <= MaxTurns * Crossings)) THEN
      WRITE(Message,'(A,ES11.4,A,ES11.4,A,I0,A)') TRIM(Who)//' closed stranded coil carries ', &
          CutTurns(1), ' and ', CutTurns(2), ' ampere-turns per turn through the two CoilSolver '// &
          'cuts, expected near 1: either each cut crosses the coil ', NINT(Crossings), ' times, '// &
          'and the check assumes one ("Single Coil Cut = Logical True" on the CoilSolver keeps '// &
          'one), or "Electrode Area" is that many times too small.'
      CALL Fatal(Caller, Message)
    END IF
    WRITE(Message,'(A,ES11.4,A,ES11.4,A)') TRIM(Who)//' closed stranded coil carries ', &
        CutTurns(1), ' and ', CutTurns(2), ' ampere-turns per turn through the two CoilSolver '// &
        'cuts, expected near 1. Its direction field (W vector "'//TRIM(WName)//'") is not its '// &
        'current round the loop: check "Coil Normal", "Coil Center", "Electrode Area" and '// &
        'that the coil really is a closed loop.'
    CALL Fatal(Caller, Message)
!------------------------------------------------------------------------------
  END SUBROUTINE CheckClosedStrandedCurrent
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
! Circulation of a closed solid (massive) coil's cut potential, measured
! without a direction field. A solid conductor of arbitrary shape has no
! Alpha/Beta faces, so ComputeCoilCirculation has no current tube density to
! integrate against and cannot be used here.
!
! For a potential with div(sigma grad W) = 0 and a jump across the cut,
!   int sigma |grad W|^2 dV = [W] * (flux of sigma grad W through the cut),
! both sides being computable from the CoilSolver's own solution. GetCoilWBase
! composes the two branches so that each is taken only where its own Dirichlet
! layer is not, so the volume integral runs over the whole loop while the flux
! is still measured at the crossings of one branch's layer. Their ratio is
! therefore the resistance of the whole loop over the resistance of the loop
! minus that layer, 1.02-1.05, which is what the composite field ramps through.
! It scales the composite field only, which the coil keeps for its DC resistance
! and where UseCurlFreeWBase is false.
!
! One crossing only. The CoilSolver pins the cut potential at every crossing of
! the cut plane, so with several crossings each segment between them is a
! separate Dirichlet problem and carries its own current 1/R_segment instead of
! one series current. No scalar normalization then gives both unit circulation
! and the right DC resistance: the conductance comes out low by
! 1 - N^2/((sum 1/R_k)(sum R_k)), measured as 12.3 % on a 3-turn helix whose
! return leg doubles one of its three segments.
!
! The CoilSolver keyword "Single Coil Cut" reduces the Dirichlet layer to one
! crossing, which is what a multi-turn coil needs: the potential then ramps once
! over the whole wire, the identity above holds for the whole wire, and the
! number of turns does not enter the normalization at all.
!------------------------------------------------------------------------------
  SUBROUTINE ComputeClosedMassiveCirculation(CompParams, CompInd)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: CompInd
    TYPE(Element_t), POINTER :: Element
    TYPE(Mesh_t), POINTER :: Mesh
    TYPE(ValueList_t), POINTER :: Material
    TYPE(Variable_t), POINTER :: PotVar
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), Wloc(:), Ploc(:), &
        Chi(:), ElCond(:), ElemFlux(:,:)
    INTEGER, ALLOCATABLE :: gIdx(:)
    LOGICAL, ALLOCATABLE :: IsCross(:,:)
    REAL(KIND=dp) :: detJ, gw(3), gc(3), sig, efl, ely, Ener, Flux(2), Mult(2), &
        Circ, Ratio, Turns, FluxRef, FluxErr, PatchSpread(2), MultMax, MultMin, &
        LayerEner(2), LayerShare(2)
    INTEGER :: e, n, gp, nmax, nno, nbulk, b, i, m, nPatch(2)
    INTEGER, POINTER :: Indexes(:)
    LOGICAL :: stat, Found, Parallel, Changed, OneCut, SingleCut
    CHARACTER(*), PARAMETER :: Caller = 'Circuits_Init'
    CHARACTER(*), PARAMETER :: MultName(2) = [ CHARACTER(32) :: &
        'Coil Potential Multiplier', 'Coil Potential Multiplier B' ]
    ! The cut potential runs over [0,1] and is pinned to exactly 0 and 1 on the
    ! two sides of the single element layer it is cut at, so half of the full
    ! range separates a crossing element from every other element of the coil.
    REAL(KIND=dp), PARAMETER :: CrossingJump = 0.5_dp
    REAL(KIND=dp), PARAMETER :: MinRatio = 0.5_dp, MaxRatio = 2.0_dp
    REAL(KIND=dp), PARAMETER :: MaxPatchSpread = 0.02_dp
    REAL(KIND=dp) :: MaxMismatch
    LOGICAL :: GotLimit
    CHARACTER(LEN=12) :: Num(6)
    CHARACTER(LEN=MAX_NAME_LEN) :: SolverProc
    CHARACTER(LEN=32) :: CondOption
!------------------------------------------------------------------------------

    ! Measuring it again on the already normalized field would just return 1.
    IF (ListCheckPresent(CompParams, 'Coil Circulation')) RETURN

    Mesh => CurrentModel % Mesh
    nmax = Mesh % MaxElementNodes
    nno = Mesh % NumberOfNodes
    nbulk = Mesh % NumberOfBulkElements
    Parallel = (ParEnv % PEs > 1)

    ! The CoilSolver returns before it scales anything on a partition that holds
    ! no element of the coil, which is the normal case for a coil small against
    ! the model, so the multipliers are missing there. Every partition that did
    ! scale got the same value and the others hold zero, so reducing over all of
    ! them hands that value to every one. It is taken by magnitude because the
    ! sign of the multiplier is the winding sense of the cut, either way round.
    DO b = 1, 2
      Mult(b) = ListGetConstReal(CompParams, MultName(b), Found)
      IF (.NOT. Found) Mult(b) = 0._dp
      MultMax = ParallelReduction(Mult(b), 2)
      MultMin = ParallelReduction(Mult(b), 1)
      Mult(b) = MERGE(MultMax, MultMin, ABS(MultMax) >= ABS(MultMin))
      IF (.NOT. Found .AND. Mult(b) /= 0._dp) &
          CALL ListAddConstReal(CompParams, MultName(b), Mult(b))
    END DO

    IF (ALL(Mult == 0._dp)) CALL Fatal(Caller, 'Component '//I2S(CompInd)// &
        ' is a closed massive coil but the CoilSolver has not run with '// &
        '"Coil Closed": there is no cut potential to normalize.')
    IF (ANY(Mult == 0._dp)) CALL Fatal(Caller, 'Component '//I2S(CompInd)// &
        ': the CoilSolver scaled the cut potential to zero current.')

    ! The CoilSolver writes this into the component when it has reduced the cut
    ! to one crossing. The wire is then cut once however many turns it makes, so
    ! the turns do not enter the normalization and are not read.
    OneCut = ListGetLogical(CompParams, 'Single Coil Cut', Found)

    IF (.NOT. OneCut) THEN
      Turns = GetConstReal(CompParams, 'Number of Turns', Found)
      IF (.NOT. Found) Turns = 1._dp
      IF (ABS(Turns - 1._dp) > 1.0e-6_dp) CALL Fatal(Caller, 'Component '//I2S(CompInd)// &
          ': a closed massive coil supports one cut crossing only, so "Number of Turns" '// &
          'must be 1: the CoilSolver pins the cut potential at every crossing and the '// &
          'segments between crossings then carry independent currents. Add "Single Coil '// &
          'Cut = Logical True" to the CoilSolver to cut the wire once instead.')
    END IF

    ! The identity holds for the conductivity the cut potential was solved with,
    ! and the circulation below reads the material 'Electric Conductivity'. A
    ! CoilSolver that solves with another conductivity biases the measurement:
    ! 'Coil Conductivity Fix' iterates it towards a uniform current density (DC
    ! resistance of a two turn helix 3.1 % too high), unity, another keyword or a tensor
    ! by an amount that depends on how non-uniform the material is. The CoilSolver
    ! is found by its procedure, as 'Coil Closed' may sit in the Components only.
    ! With 'Single Coil Cut', or when the SIF does not give the key of the fix, it
    ! leaves this coil out of the conductivity fix (DEV-1747), so the fix and 'Coil
    ! Anisotropic', which acts only with it, are reported only for a given key without
    ! 'Single Coil Cut'. Before, the fix ran on the coil and both were always reported.
    ! SingleCut reads the input and not OneCut, which the CoilSolver does not set on a
    ! rank without coil elements.
    DO i = 1, CurrentModel % NumberOfSolvers
      SolverProc = ListGetString(CurrentModel % Solvers(i) % Values, 'Procedure', Found)
      IF (.NOT. Found) CYCLE
      IF (INDEX(SolverProc, 'CoilSolver') == 0 .AND. INDEX(SolverProc, 'coilsolver') == 0) CYCLE
      CondOption = ' '
      SingleCut = ListGetLogical(CurrentModel % Solvers(i) % Values, 'Single Coil Cut', Found) .OR. &
          ListGetLogicalAnyComponent(CurrentModel, 'Single Coil Cut')
      IF (.NOT. SingleCut .AND. &
          ListGetLogical(CurrentModel % Solvers(i) % Values, 'Coil Conductivity Fix', Found)) THEN
        CondOption = '"Coil Conductivity Fix"'
        IF (ListGetLogical(CurrentModel % Solvers(i) % Values, 'Coil Anisotropic', Found)) &
            CondOption = '"Coil Anisotropic"'
      END IF
      IF (ListGetLogical(CurrentModel % Solvers(i) % Values, 'Use Unity Conductivity', Found)) &
          CondOption = '"Use Unity Conductivity"'
      SolverProc = ListGetString(CurrentModel % Solvers(i) % Values, 'Electric Conductivity Name', Found)
      IF (Found .AND. SolverProc /= 'Electric Conductivity' .AND. SolverProc /= 'electric conductivity') &
          CondOption = '"Electric Conductivity Name"'
      IF (LEN_TRIM(CondOption) == 0) CYCLE
      CALL Warn(Caller, 'Solver '//I2S(i)//' runs the CoilSolver with '//TRIM(CondOption)// &
          ', so its cut potential is not solved with the material "Electric Conductivity" '// &
          'this circulation uses. Component '//I2S(CompInd)//' will get a biased circulation '// &
          'and a biased DC resistance.')
    END DO

    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), Wloc(nmax), Ploc(nmax), Chi(nmax), ElCond(nmax))
    ALLOCATE(IsCross(nbulk,2), ElemFlux(nbulk,2), gIdx(nno))
    IsCross = .FALSE.
    ElemFlux = 0._dp

    DO i = 1, nno
      gIdx(i) = i
    END DO
    IF (Parallel) THEN
      IF (ASSOCIATED(Mesh % ParallelInfo % GlobalDOFs)) &
          gIdx(1:nno) = Mesh % ParallelInfo % GlobalDOFs(1:nno)
    END IF

    Ener = 0._dp
    Flux = 0._dp
    LayerEner = 0._dp

    DO e = 1, GetNOFActive()
      Element => GetActiveElement(e)
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      n = GetElementNOFNodes(Element)
      Indexes => Element % NodeIndexes
      CALL GetElementNodes(Nodes, Element)
      CALL GetCoilWBase(Element, n, CompParams, Wloc)

      Material => GetMaterial(Element)
      ElCond(1:n) = GetReal(Material, 'Electric Conductivity', Found, Element)
      IF (.NOT. Found) ElCond(1:n) = 1._dp

      IP = GaussPoints(Element)
      DO gp = 1, IP % n
        stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
            detJ, Basis, dBasisdx)
        gw = MATMUL(Wloc(1:n), dBasisdx(1:n,:))
        sig = SUM(Basis(1:n) * ElCond(1:n))
        Ener = Ener + IP % s(gp) * detJ * sig * SUM(gw*gw)
      END DO

      DO b = 1, 2
        IF (b == 1) THEN
          PotVar => VariableGet(Mesh % Variables, 'CoilPot')
        ELSE
          PotVar => VariableGet(Mesh % Variables, 'CoilPotB')
        END IF
        IF (.NOT. ASSOCIATED(PotVar)) CYCLE
        IF (ANY(PotVar % Perm(Indexes(1:n)) == 0)) CYCLE
        Ploc(1:n) = PotVar % Values(PotVar % Perm(Indexes(1:n))) / Mult(b)
        IF (MAXVAL(Ploc(1:n)) - MINVAL(Ploc(1:n)) < CrossingJump) CYCLE

        IsCross(Element % ElementIndex, b) = .TRUE.
        WHERE (Ploc(1:n) > 0.5_dp)
          Chi(1:n) = 1._dp
        ELSEWHERE
          Chi(1:n) = 0._dp
        END WHERE

        efl = 0._dp
        ely = 0._dp
        DO gp = 1, IP % n
          stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
              detJ, Basis, dBasisdx)
          gw = MATMUL(Wloc(1:n), dBasisdx(1:n,:))
          gc = MATMUL(Chi(1:n), dBasisdx(1:n,:))
          sig = SUM(Basis(1:n) * ElCond(1:n))
          efl = efl + IP % s(gp) * detJ * sig * SUM(gc*gw)
          ely = ely + IP % s(gp) * detJ * sig * SUM(gw*gw)
        END DO
        ElemFlux(Element % ElementIndex, b) = efl
        Flux(b) = Flux(b) + efl
        LayerEner(b) = LayerEner(b) + ely
      END DO
    END DO

    Ener = ParallelReduction(Ener)
    ! The sign is the winding sense of the cut, which carries no information here.
    DO b = 1, 2
      Flux(b) = ABS(ParallelReduction(Flux(b)))
      LayerEner(b) = ParallelReduction(LayerEner(b))
    END DO

    ! The branches are cut in different places, so their crossings are two cross
    ! sections of the same series loop: equal up to the discretization error.
    IF (ALL(Flux > 0._dp)) THEN
      FluxRef = 0.5_dp * (Flux(1) + Flux(2))
      FluxErr = ABS(Flux(1) - Flux(2)) / FluxRef
    ELSE
      FluxRef = MAXVAL(Flux)
      FluxErr = 0._dp
    END IF

    IF (FluxRef <= 0._dp) CALL Fatal(Caller, 'Component '//I2S(CompInd)// &
        ': no cut crossing of the closed massive coil carries any current. '// &
        'Check "Coil Normal" and "Coil Center".')

    Ratio = Ener / FluxRef
    Circ = Ratio

    ! The composite field is smooth across both layers, so the part of its loss
    ! in a layer is the share of the loop resistance that layer takes; the two
    ! add up to the circulation excess. A slab along the wire takes a large one.
    LayerShare = 0._dp
    IF (Ener > 0._dp) LayerShare = LayerEner / Ener

    CALL CountCrossingPatches()

    WRITE(Message,'(A,ES13.6)') 'Component '//I2S(CompInd)// &
        ' closed massive coil circulation: ', Circ
    CALL Info(Caller, Message, Level=5)
    WRITE(Message,'(A,ES11.4,A,ES11.4,A,ES9.2)') 'Component '//I2S(CompInd)// &
        ' cut crossing flux: branch A ', Flux(1), ', branch B ', Flux(2), &
        ', relative difference ', FluxErr
    CALL Info(Caller, Message, Level=5)
    WRITE(Message,'(A,ES9.2,A,ES9.2)') 'Component '//I2S(CompInd)// &
        ' share of the loop resistance in the cut layer: branch A ', LayerShare(1), &
        ', branch B ', LayerShare(2)
    CALL Info(Caller, Message, Level=5)
    WRITE(Message,'(A,ES9.2,A,ES9.2,A)') 'Component '//I2S(CompInd)// &
        ' cut crossing patches: '//I2S(nPatch(1))//' (branch A) and '// &
        I2S(nPatch(2))//' (branch B), flux spread ', PatchSpread(1), ' and ', &
        PatchSpread(2), ' over one turn'
    CALL Info(Caller, Message, Level=5)

    IF (MAXVAL(PatchSpread) > MaxPatchSpread) THEN
      WRITE(Message,'(A,ES11.4,A)') 'Component '//I2S(CompInd)//': the cut crossings '// &
          'of the closed massive coil carry currents that differ by ', &
          MAXVAL(PatchSpread), '. They are cross sections of one series loop, so the '// &
          'cut potential is not a valid direction field: each crossing is pinned '// &
          'separately and ramps over its own segment.'
      CALL Warn(Caller, Message)
    END IF

    IF (Ratio < MinRatio .OR. Ratio > MaxRatio) THEN
      WRITE(Message,'(A,ES13.6,A)') 'Component '//I2S(CompInd)// &
          ' closed massive coil circulation per turn is ', Ratio, ', expected near 1. '// &
          'The CoilSolver cut potential is not a valid direction field: check '// &
          '"Coil Normal", "Coil Center" and that the coil really is a closed loop.'
      CALL Fatal(Caller, Message)
    END IF

    IF (ANY(nPatch /= 1)) THEN
      IF (OneCut) THEN
        CALL Fatal(Caller, 'Component '//I2S(CompInd)//': the cut potential still jumps '// &
            'on '//I2S(nPatch(1))//' patches (branch A) and '//I2S(nPatch(2))// &
            ' (branch B), so the CoilSolver did not reduce the cut to one crossing and '// &
            'the segments between the crossings carry currents of their own: the '// &
            'resistance of this component would be wrong. Check "Coil Normal" and '// &
            '"Coil Center", and that the coil is one connected loop. Unless "Coil Tangent" '// &
            'is given, the CoilSolver chooses the cut of a coil with "Single Coil Cut" itself '// &
            'and lists the half planes it tried at info level 5; "Coil Tangent" and "Coil '// &
            'Center" in the component set it by hand.')
      ELSE
        CALL Fatal(Caller, 'Component '//I2S(CompInd)//': the cut plane crosses the '// &
            'coil on '//I2S(nPatch(1))//' patches (branch A) and '//I2S(nPatch(2))// &
            ' (branch B); a closed massive coil supports one crossing only. Check '// &
            '"Coil Normal" and "Coil Center".')
      END IF
    END IF

    ! The DC resistance comes from the field joined from both branches, so it is
    ! off by up to about half of what they disagree by. The currents come from that
    ! field only where UseCurlFreeWBase is false.
    MaxMismatch = GetConstReal(CompParams, 'Coil Cut Disagreement Limit', GotLimit)
    IF (.NOT. GotLimit) MaxMismatch = MIN(MAX(MinCutBranchMismatch, &
        CutLayerShareMismatch * (Circ - 1._dp)), MaxCutBranchMismatch)
    IF (FluxErr > MaxMismatch) THEN
      WRITE(Num(1),'(ES12.5)') Flux(1)
      WRITE(Num(2),'(ES12.5)') Flux(2)
      WRITE(Num(3),'(F7.2,A)') 100*FluxErr, ' %'
      WRITE(Num(4),'(F7.2,A)') 100*MaxMismatch, ' %'
      WRITE(Num(5),'(F7.2,A)') 100*LayerShare(1), ' %'
      WRITE(Num(6),'(F7.2,A)') 100*LayerShare(2), ' %'
      CALL Fatal(Caller, 'Component '//I2S(CompInd)//': the two branches of the cut of '// &
          'the closed massive coil disagree on the loop current, branch A '// &
          TRIM(ADJUSTL(Num(1)))//' and branch B '//TRIM(ADJUSTL(Num(2)))//', by '// &
          TRIM(ADJUSTL(Num(3)))//' where a clean cut of this mesh gives at most '// &
          TRIM(ADJUSTL(Num(4)))//'. The cut layer of branch A takes '//TRIM(ADJUSTL(Num(5)))// &
          ' of the loop resistance, that of branch B '//TRIM(ADJUSTL(Num(6)))// &
          ', and a layer that runs along the wire takes a large share. '// &
          'One of the two cuts is not a cross section of the wire, '// &
          'and the DC resistance, with time stepping of order 2 and above also the '// &
          'loss, would be wrong. Unless "Coil '// &
          'Tangent" is given, the CoilSolver chooses the cut of a coil with "Single Coil Cut" '// &
          'itself and lists the half planes it tried at info level 5; "Coil Tangent" and '// &
          '"Coil Center" in the component set it by hand. A mesh much coarser or graded '// &
          'along the wire can make even clean cuts disagree: remesh the wire, or set '// &
          '"Coil Cut Disagreement Limit" in the component to the fraction to accept.')
    END IF

    CALL ListAddConstReal(CompParams, 'Coil Circulation', Circ)

    DEALLOCATE(Basis, dBasisdx, Wloc, Ploc, Chi, ElCond, IsCross, ElemFlux, gIdx)

  CONTAINS

    ! Label the crossing elements of each branch into connected patches and sum
    ! the flux per patch. The crossing elements are few, so every partition
    ! gathers all of them by their global node indices and labels them itself:
    ! the count is exact in parallel too, also for a patch that straddles
    ! partitions. The patches are cross sections of one series loop, so a spread
    ! of the flux between them is the cut potential driving a different current
    ! through each of them.
    !--------------------------------------------------------------------------
    SUBROUTINE CountCrossingPatches()
      INTEGER :: nw, nLoc, nAll, nId, k, p, q, LastId, ierr, comm, nPE
      INTEGER, ALLOCATABLE :: LocNodes(:), AllNodes(:), Counts(:), Displ(:), &
          Srt(:), Order(:), Uid(:), Lab(:), Self(:)
      REAL(KIND=dp), ALLOCATABLE :: LocFlux(:), AllFlux(:), PatchFlux(:)

      nw = nmax
      IF (Parallel) THEN
        nw = ParallelReduction(nw, 2)
        ! The communicator ParallelReduction uses, so the same ranks take part.
        comm = ParEnv % ActiveComm
        IF (COUNT(ParEnv % Active) <= 0) comm = ELMER_COMM_WORLD
        CALL MPI_COMM_SIZE(comm, nPE, ierr)
        ALLOCATE(Counts(nPE), Displ(nPE))
      END IF

      PatchSpread = 0._dp
      DO b = 1, 2
        nLoc = COUNT(IsCross(:,b))
        ALLOCATE(LocNodes(nw*MAX(nLoc,1)), LocFlux(MAX(nLoc,1)))
        LocNodes = 0
        LocFlux = 0._dp
        k = 0
        DO e = 1, nbulk
          IF (.NOT. IsCross(e,b)) CYCLE
          Element => Mesh % Elements(e)
          n = Element % TYPE % NumberOfNodes
          LocNodes(k*nw+1:k*nw+n) = gIdx(Element % NodeIndexes(1:n))
          k = k + 1
          LocFlux(k) = ElemFlux(e,b)
        END DO

        IF (Parallel) THEN
          CALL MPI_ALLGATHER(nLoc, 1, MPI_INTEGER, Counts, 1, MPI_INTEGER, comm, ierr)
          nAll = SUM(Counts)
          Displ(1) = 0
          DO p = 2, nPE
            Displ(p) = Displ(p-1) + Counts(p-1)
          END DO
          ALLOCATE(AllNodes(nw*MAX(nAll,1)), AllFlux(MAX(nAll,1)))
          AllNodes = 0
          AllFlux = 0._dp
          CALL MPI_ALLGATHERV(LocFlux, nLoc, MPI_DOUBLE_PRECISION, AllFlux, Counts, &
              Displ, MPI_DOUBLE_PRECISION, comm, ierr)
          CALL MPI_ALLGATHERV(LocNodes, nw*nLoc, MPI_INTEGER, AllNodes, nw*Counts, &
              nw*Displ, MPI_INTEGER, comm, ierr)
        ELSE
          nAll = nLoc
          ALLOCATE(AllNodes(SIZE(LocNodes)), AllFlux(SIZE(LocFlux)))
          AllNodes = LocNodes
          AllFlux = LocFlux
        END IF

        ! Number the distinct nodes 1..nId; 0 pads the elements with fewer nodes.
        k = nw*nAll
        ALLOCATE(Srt(MAX(k,1)), Order(MAX(k,1)), Uid(MAX(k,1)))
        Srt(1:k) = AllNodes(1:k)
        DO p = 1, k
          Order(p) = p
        END DO
        CALL SortI(k, Srt, Order)
        Uid = 0
        nId = 0
        LastId = 0
        DO p = 1, k
          IF (Srt(p) == 0) CYCLE
          IF (Srt(p) /= LastId) THEN
            nId = nId + 1
            LastId = Srt(p)
          END IF
          Uid(Order(p)) = nId
        END DO

        ALLOCATE(Lab(MAX(nId,1)), Self(MAX(nId,1)), PatchFlux(MAX(nId,1)))
        DO p = 1, nId
          Self(p) = p
        END DO
        Lab = Self
        Changed = .TRUE.
        DO WHILE (Changed)
          Changed = .FALSE.
          DO e = 0, nAll-1
            m = 0
            DO p = e*nw+1, e*nw+nw
              IF (Uid(p) > 0) m = MAX(m, Lab(Uid(p)))
            END DO
            DO p = e*nw+1, e*nw+nw
              IF (Uid(p) == 0) CYCLE
              IF (Lab(Uid(p)) /= m) THEN
                Lab(Uid(p)) = m
                Changed = .TRUE.
              END IF
            END DO
          END DO
        END DO

        ! Each patch is labelled by its largest node number, which labels itself.
        PatchFlux = 0._dp
        DO e = 0, nAll-1
          q = Lab(Uid(e*nw+1))
          PatchFlux(q) = PatchFlux(q) + AllFlux(e+1)
        END DO
        nPatch(b) = COUNT(Lab(1:nId) == Self(1:nId))
        IF (nPatch(b) > 1) THEN
          PatchFlux = ABS(PatchFlux)
          PatchSpread(b) = nPatch(b) * (MAXVAL(PatchFlux(1:nId)) - &
              MINVAL(PatchFlux(1:nId), Lab(1:nId) == Self(1:nId))) / SUM(PatchFlux(1:nId))
        END IF

        DEALLOCATE(LocNodes, LocFlux, AllNodes, AllFlux, Srt, Order, Uid, Lab, Self, PatchFlux)
      END DO
    END SUBROUTINE CountCrossingPatches
!------------------------------------------------------------------------------
  END SUBROUTINE ComputeClosedMassiveCirculation
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE ComputeFoilSheetSign(Comp, CompParams)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), sStack(:), sAcross(:), Wloc(:)
    REAL(KIND=dp), ALLOCATABLE :: dNode(:), aNode(:)
    LOGICAL, ALLOCATABLE :: inBlk(:), skipn(:)
    REAL(KIND=dp) :: detJ, gw(3), tv(3), flux, sgn
    INTEGER :: e, n, gp, nmax, nno, i, v, gnode, ind, nPiece
    INTEGER :: pCell(MaxFoilSheetPieces), pSeg(MaxFoilSheetPieces)
    REAL(KIND=dp) :: pVol(MaxFoilSheetPieces), pBary(4,MaxFoilSheetPieces)
    REAL(KIND=dp) :: volerr, dmax, amax, cval, contr, Vpar
    REAL(KIND=dp) :: scov, tcov, ve, volerrW, dmaxC, h, dd, cpl9(9), gv(6), wsplit, wvol
    TYPE(FoilSheetQuad_t) :: WQ
    INTEGER :: nWedge, nCurved, nFolded, j, EdgeBasisDegree
    INTEGER, PARAMETER :: E1(9) = [1,2,3,4,5,6,1,2,3], E2(9) = [2,3,1,5,6,4,4,5,6]
    LOGICAL :: Classic, PiolaVersion
    LOGICAL, ALLOCATABLE :: curved(:)
    TYPE(Mesh_t), POINTER :: Mesh
    LOGICAL :: stat

    Mesh => CurrentModel % Mesh
    nmax = Mesh % MaxElementNodes
    nno = Mesh % NumberOfNodes
    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), sStack(nmax), sAcross(nmax), Wloc(nmax))
    ALLOCATE(dNode(nno), aNode(nno), inBlk(nno), skipn(nno), curved(nno))
    dNode = 0._dp; aNode = 0._dp; inBlk = .FALSE.; skipn = .FALSE.; curved = .FALSE.
    flux = 0._dp
    volerr = 0._dp
    volerrW = 0._dp
    scov = 0._dp
    tcov = 0._dp
    wsplit = 0._dp
    wvol = 0._dp
    nWedge = 0
    nCurved = 0
    nFolded = 0
    Classic = .TRUE.
    IF (ASSOCIATED(CurrentModel % CircuitModel)) THEN
      IF (ASSOCIATED(CurrentModel % CircuitModel % ASolver)) THEN
        CALL EdgeElementStyle(CurrentModel % CircuitModel % ASolver % Values, PiolaVersion, &
            BasisDegree = EdgeBasisDegree)
        Classic = .NOT. PiolaVersion .AND. EdgeBasisDegree <= 1
      END IF
    END IF

    ! A node is interior to the coil block when every element that carries its
    ! basis function is a block element, it is not on a mesh boundary, and it is
    ! not shared with another partition. Only there must the discrete divergence
    ! of the strand source vanish; on the electrodes and the block surface it
    ! carries the terminal current and is nonzero by design.
    DO e = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(e)
      n = Element % TYPE % NumberOfNodes
      IF (ASSOCIATED(GetComponentParams(Element), CompParams)) THEN
        inBlk(Element % NodeIndexes(1:n)) = .TRUE.
      ELSE
        skipn(Element % NodeIndexes(1:n)) = .TRUE.
      END IF
    END DO
    DO e = Mesh % NumberOfBulkElements + 1, &
           Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements
      Element => Mesh % Elements(e)
      n = Element % TYPE % NumberOfNodes
      skipn(Element % NodeIndexes(1:n)) = .TRUE.
    END DO
    IF (ASSOCIATED(Mesh % ParallelInfo % GInterface)) THEN
      WHERE (Mesh % ParallelInfo % GInterface(1:nno)) skipn = .TRUE.
    END IF

    DO e = 1, GetNOFActive()
      Element => GetActiveElement(e)
      IF (.NOT. ASSOCIATED(GetComponentParams(Element), CompParams)) CYCLE
      n = GetElementNOFNodes(Element)
      CALL GetElementNodes(Nodes, Element)
      CALL GetFlatWireLocalFields(Comp % StackAlongAlpha, Element, n, sStack, sAcross)
      CALL GetCoilWBase(Element, n, CompParams, Wloc)
      IP = GaussPoints(Element)
      ve = 0._dp
      DO gp = 1, IP % n
        stat = ElementInfo(Element, Nodes, IP % U(gp), IP % V(gp), IP % W(gp), &
            detJ, Basis, dBasisdx)
        gw = MATMUL(Wloc(1:n), dBasisdx(1:n,:))
        tv = FoilSheetDirection(sStack, sAcross, dBasisdx, n, 1._dp)
        flux = flux + IP % s(gp) * detJ * SUM(gw*tv)
        ve = ve + IP % s(gp) * detJ
      END DO

      ! Clipping checks (a) and (c): the pieces must fill the element exactly,
      ! and a strand-wise constant source built on them must have zero discrete
      ! divergence at every interior node, for an arbitrary set of strand
      ! currents. The currents are a fixed function of the strand index so that
      ! every partition uses the same ones.
      IF (n == 6 .AND. Element % TYPE % ElementCode == 706) THEN
        ! The virtual tetrahedra tile the straight-sided wedge, which is the
        ! wedge itself only where its quadrilateral faces are planar; and the
        ! source is exactly solenoidal against the wedge basis only where the
        ! wedge is affine (top triangle a translate of the bottom one). A warped
        ! face shared by two wedges moves volume from one to the other, so the
        ! block totals agree up to its boundary faces and tangled wedges.
        nWedge = nWedge + 1
        h = MAX(MAXVAL(ABS(Nodes % x(1:6) - Nodes % x(1))), &
            MAXVAL(ABS(Nodes % y(1:6) - Nodes % y(1))), MAXVAL(ABS(Nodes % z(1:6) - Nodes % z(1))))
        dd = ABS(Nodes % x(5) - Nodes % x(2) - Nodes % x(4) + Nodes % x(1)) + &
             ABS(Nodes % y(5) - Nodes % y(2) - Nodes % y(4) + Nodes % y(1)) + &
             ABS(Nodes % z(5) - Nodes % z(2) - Nodes % z(4) + Nodes % z(1)) + &
             ABS(Nodes % x(6) - Nodes % x(3) - Nodes % x(4) + Nodes % x(1)) + &
             ABS(Nodes % y(6) - Nodes % y(3) - Nodes % y(4) + Nodes % y(1)) + &
             ABS(Nodes % z(6) - Nodes % z(3) - Nodes % z(4) + Nodes % z(1))
        IF (dd > 1.0e-10_dp * h) THEN
          nCurved = nCurved + 1
          curved(Element % NodeIndexes(1:6)) = .TRUE.
        END IF
        CALL FoilSheetWedgePieces(Comp % nCells, Comp % nSegments, Comp % nSublayers, &
            Comp % FillFactor, Element, sStack, sAcross, WQ, .FALSE.)
        IF (Comp % nSublayers == 1) volerr = MAX(volerr, &
            ABS(SUM(WQ % pAbs(1:WQ % nItem)) / SUM(WQ % WVol) - 1._dp))
        volerrW = MAX(volerrW, ABS(SUM(WQ % WVol) / ve - 1._dp))
        wsplit = wsplit + SUM(WQ % WVol)
        wvol = wvol + ve
        IF (ANY(WQ % WVol < 0._dp)) nFolded = nFolded + 1
        scov = scov + 6._dp * SUM(WQ % pAbs(1:WQ % nItem))
        tcov = tcov + 6._dp * ve
        DO i = 1, WQ % nItem
          ind = (WQ % pCell(i)-1) * Comp % nSegments + WQ % pSeg(i)
          cval = SIN(1.234_dp*ind) + 0.5_dp*COS(2.345_dp*ind)
          ! The source the kernels assemble, against the gradient of every
          ! wedge nodal function: through the edge dofs for the mapped
          ! coupling, at the piece point otherwise.
          IF (Classic) THEN
            CALL FoilSheetWedgeCoupling(WQ, i, WQ % pT(:,i), cpl9)
            gv = 0._dp
            DO j = 1, 9
              gv(E2(j)) = gv(E2(j)) + cpl9(j) * WQ % WFlip(j)
              gv(E1(j)) = gv(E1(j)) - cpl9(j) * WQ % WFlip(j)
            END DO
          ELSE
            stat = ElementInfo(Element, Nodes, WQ % pRef(1,i), WQ % pRef(2,i), WQ % pRef(3,i), &
                detJ, Basis, dBasisdx)
            gv = MATMUL(dBasisdx(1:6,:), WQ % pT(:,i))
          END IF
          DO v = 1, 6
            gnode = Element % NodeIndexes(v)
            contr = cval * gv(v) * WQ % pAbs(i)
            dNode(gnode) = dNode(gnode) + contr
            aNode(gnode) = aNode(gnode) + ABS(contr)
          END DO
        END DO
        CYCLE
      END IF
      IF (n /= 4 .OR. Element % TYPE % ElementCode /= 504) CYCLE
      CALL FoilSheetPieces(Comp % nCells, Comp % nSegments, sStack(1:4), sAcross(1:4), &
          nPiece, pCell, pSeg, pVol, pBary, Comp % nSublayers, Comp % FillFactor)
      ! One band per turn tiles the element; copper only bands cover the fill
      ! factor of it, so the global coverage is the check there.
      IF (Comp % nSublayers == 1) volerr = MAX(volerr, ABS(SUM(pVol(1:nPiece)) - 1._dp))
      scov = scov + SUM(pVol(1:nPiece)) * detJ
      tcov = tcov + detJ
      stat = ElementInfo(Element, Nodes, 0.25_dp, 0.25_dp, 0.25_dp, detJ, Basis, dBasisdx)
      tv = FoilSheetDirection(sStack, sAcross, dBasisdx, n, 1._dp)
      Vpar = detJ / 6._dp
      DO i = 1, nPiece
        ind = (pCell(i)-1) * Comp % nSegments + pSeg(i)  ! pCell is the sub-layer here
        cval = SIN(1.234_dp*ind) + 0.5_dp*COS(2.345_dp*ind)
        DO v = 1, 4
          gnode = Element % NodeIndexes(v)
          contr = cval * SUM(tv*dBasisdx(v,:)) * pVol(i) * Vpar
          dNode(gnode) = dNode(gnode) + contr
          aNode(gnode) = aNode(gnode) + ABS(contr)
        END DO
      END DO
    END DO

    dmax = 0._dp; amax = 0._dp; dmaxC = 0._dp
    DO i = 1, nno
      IF (.NOT. inBlk(i) .OR. skipn(i)) CYCLE
      IF (curved(i)) THEN
        dmaxC = MAX(dmaxC, ABS(dNode(i)))
      ELSE
        dmax = MAX(dmax, ABS(dNode(i)))
      END IF
      amax = MAX(amax, aNode(i))
    END DO
    dmax = ParallelReduction(dmax, 2)
    dmaxC = ParallelReduction(dmaxC, 2)
    amax = ParallelReduction(amax, 2)
    volerr = ParallelReduction(volerr, 2)
    volerrW = ParallelReduction(volerrW, 2)
    nWedge = ParallelReduction(nWedge)
    nCurved = ParallelReduction(nCurved)
    nFolded = ParallelReduction(nFolded)
    wsplit = ParallelReduction(wsplit)
    wvol = ParallelReduction(wvol)

    flux = ParallelReduction(flux)
    sgn = 1._dp
    IF (flux < 0._dp) sgn = -1._dp
    CALL ListAddConstReal(CompParams, 'Foil Sheet Direction Sign', sgn)
    WRITE(Message,'(A,F5.1,A,ES12.5)') 'Foil sheet strand direction sign ', sgn, &
        ', int gradW . (gA x gB) = ', flux
    CALL Info('Circuits_Init', Message, Level=5)

    scov = ParallelReduction(scov)
    tcov = ParallelReduction(tcov)
    IF (Comp % nSublayers == 1) THEN
      WRITE(Message,'(A,ES10.3)') 'Foil sheet clipping, max |sum(piece vol)/V - 1| over block: ', volerr
    ELSE
      WRITE(Message,'(A,F10.7,A,F10.7)') 'Foil sheet clipping, strand volume / block volume: ', &
          scov / MAX(tcov, TINY(tcov)), ', fill factor ', Comp % FillFactor
    END IF
    CALL Info('Circuits_Init', Message, Level=5)
    WRITE(Message,'(A,ES10.3,A,ES10.3,A,ES10.3)') &
        'Foil sheet source divergence at interior nodes: max ', MAX(dmax, dmaxC), &
        ' of scale ', amax, ', relative ', MAX(dmax, dmaxC) / MAX(amax, TINY(amax))
    CALL Info('Circuits_Init', Message, Level=5)
    ! The pieces live in the classic reference elements, not in the Piola ones.
    IF (.NOT. Classic) CALL Warn('Circuits_Init', 'Foil sheet strand integrals assume the '// &
        'classic lowest order edge basis; with "Use Piola Transform" or "Quadratic '// &
        'Approximation" they are wrong')
    IF (nWedge > 0) THEN
      WRITE(Message,'(A,I0,A,I0,A,I0,A,ES10.3,A,ES10.3,A,ES10.3,A,ES10.3)') 'Foil sheet wedges: ', &
          nWedge, ' (', nCurved, ' not affine, ', nFolded, ' with a folded split), '// &
          'split volume / wedge volume - 1: max |per wedge| ', volerrW, ', over the block ', &
          wsplit / MAX(wvol, TINY(wvol)) - 1._dp, &
          ', source divergence relative: affine part ', dmax / MAX(amax, TINY(amax)), &
          ', at nodes of non-affine wedges ', dmaxC / MAX(amax, TINY(amax))
      CALL Info('Circuits_Init', Message, Level=5)
    END IF

    DEALLOCATE(Basis, dBasisdx, sStack, sAcross, Wloc, dNode, aNode, inBlk, skipn, curved)
!------------------------------------------------------------------------------
  END SUBROUTINE ComputeFoilSheetSign
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Geometric fill factor f = nStack*t_c/L_stack [* nAcross*w_c/L_across]. The
!> block lengths follow from the normalized direction fields, L = V/int|grad s|.
!------------------------------------------------------------------------------
  SUBROUTINE ComputeFlatWireFillFactor(Comp, CompParams)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), sStack(:), sAcross(:)
    REAL(KIND=dp) :: Vol, GradStack, GradAcross, detJ, Lstack, Lacross, tc, wc, f
    INTEGER :: t, n, i, nmax
    LOGICAL :: stat, Found, Parallel

    nmax = CurrentModel % Mesh % MaxElementNodes
    ALLOCATE(Basis(nmax), dBasisdx(nmax,3), sStack(nmax), sAcross(nmax))

    Vol = 0._dp
    GradStack = 0._dp
    GradAcross = 0._dp
    DO t=1,GetNOFActive()
      Element => GetActiveElement(t)
      IF (.NOT. ElAssocToComp(Element, Comp)) CYCLE
      n = GetElementNOFNodes(Element)
      CALL GetElementNodes(Nodes, Element)
      CALL GetFlatWireLocalFields(Comp % StackAlongAlpha, Element, n, sStack, sAcross)
      IP = GaussPoints(Element)
      DO i=1,IP % n
        stat = ElementInfo(Element, Nodes, IP % U(i), IP % V(i), IP % W(i), detJ, Basis, dBasisdx)
        Vol = Vol + IP % s(i)*detJ
        GradStack = GradStack + IP % s(i)*detJ*SQRT(SUM(MATMUL(sStack(1:n), dBasisdx(1:n,:))**2))
        GradAcross = GradAcross + IP % s(i)*detJ*SQRT(SUM(MATMUL(sAcross(1:n), dBasisdx(1:n,:))**2))
      END DO
    END DO

    Parallel = (ParEnv % PEs > 1) .AND. .NOT. CurrentModel % Mesh % SingleMesh
    IF (Parallel) THEN
      Vol = ParallelReduction(Vol)
      GradStack = ParallelReduction(GradStack)
      GradAcross = ParallelReduction(GradAcross)
    END IF
    IF (GradStack <= 0._dp .OR. GradAcross <= 0._dp) &
        CALL Fatal('ComputeFlatWireFillFactor','Direction fields are constant over the component!')

    Lstack = Vol / GradStack
    Lacross = Vol / GradAcross

    tc = GetConstReal(CompParams, 'Conductor Thickness', Found)
    f = Comp % nStack * tc / Lstack
    wc = GetConstReal(CompParams, 'Conductor Width', Found)
    IF (Found) f = f * Comp % nAcross * wc / Lacross

    WRITE(Message,'(A,ES12.5,A,ES12.5)') 'Flat wire block length along stack ',Lstack,' across ',Lacross
    CALL Info('ComputeFlatWireFillFactor',Message,Level=6)
    IF (f <= 0._dp .OR. f > 1._dp) THEN
      WRITE(Message,'(A,ES12.5)') 'Flat wire fill factor out of (0,1]: ',f
      CALL Fatal('ComputeFlatWireFillFactor',Message)
    END IF
    Comp % FillFactor = f
!------------------------------------------------------------------------------
  END SUBROUTINE ComputeFlatWireFillFactor
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Work out once which elements belong to which component.
!>
!> The assembly and both matrix structure passes used to be shaped as a loop over
!> components containing a loop over every element, testing ElAssocToComp() on
!> each - so the mesh was walked once per component, with a GetBC() and a keyword
!> lookup at every step. That is O(n_components * n_elements) per assembly, per
!> timestep, per nonlinear iteration.
!>
!> ElAssocToComp() is still the only thing that decides membership here, so the
!> semantics are reproduced rather than restated: this simply asks it once. The
!> lists come out in ascending element order, and the users walk them backwards to
!> keep the accumulation order - and hence the floating point result - exactly what
!> it was.
!------------------------------------------------------------------------------
  SUBROUTINE BuildComponentElementLists()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(Element_t), POINTER :: Element
    INTEGER :: p, CompInd, q, nA, nB, nActive, nBound
    INTEGER :: TotA, TotB
    CHARACTER(*), PARAMETER :: Caller = 'BuildComponentElementLists'

    nActive = GetNOFActive()
    nBound = GetNOFBoundaryElements()
    TotA = 0; TotB = 0

    DO p=1,CurrentModel % CircuitModel % n_Circuits
      Circuit => CurrentModel % CircuitModel % Circuits(p)

      DO CompInd=1,Circuit % n_comp
        Comp => Circuit % Components(CompInd)

        IF( ALLOCATED(Comp % ElemIdx) ) DEALLOCATE(Comp % ElemIdx)
        IF( ALLOCATED(Comp % BCElemIdx) ) DEALLOCATE(Comp % BCElemIdx)

        ! Count, then fill. Two passes rather than a growable list, since the
        ! whole point is to pay for this once.
        nA = 0
        DO q=1,nActive
          Element => GetActiveElement(q)
          IF( ElAssocToComp(Element, Comp) ) nA = nA + 1
        END DO
        nB = 0
        DO q=1,nBound
          Element => GetBoundaryElement(q)
          IF( ElAssocToComp(Element, Comp) ) nB = nB + 1
        END DO

        ALLOCATE( Comp % ElemIdx(nA), Comp % BCElemIdx(nB) )

        nA = 0
        DO q=1,nActive
          Element => GetActiveElement(q)
          IF( ElAssocToComp(Element, Comp) ) THEN
            nA = nA + 1
            Comp % ElemIdx(nA) = q
          END IF
        END DO
        nB = 0
        DO q=1,nBound
          Element => GetBoundaryElement(q)
          IF( ElAssocToComp(Element, Comp) ) THEN
            nB = nB + 1
            Comp % BCElemIdx(nB) = q
          END IF
        END DO

        TotA = TotA + nA
        TotB = TotB + nB
      END DO
    END DO

    CALL Info(Caller,'Element lists built for the components: '//I2S(TotA)//&
        ' bulk and '//I2S(TotB)//' boundary elements out of '//I2S(nActive)//&
        ' and '//I2S(nBound),Level=8)
!------------------------------------------------------------------------------
  END SUBROUTINE BuildComponentElementLists
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Check once that every named circuit source can actually be found.
!>
!> The assembly reads the sources with GetCReal() every time it runs and falls
!> back to zero without complaint when the name resolves nowhere. Since the names
!> come from MATC definitions ("C.1.source.1 = ...") and the values from a
!> different section of the sif, a typo in either is easy to make and produces a
!> circuit that is simply not excited - a plausible looking, entirely wrong,
!> solution. Look the names up once here instead and say so.
!------------------------------------------------------------------------------
  SUBROUTINE CheckCircuitSources()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(ValueList_t), POINTER :: Params, BF
    INTEGER :: p, i, nMissing
    LOGICAL :: FoundIt
    CHARACTER(LEN=MAX_NAME_LEN) :: sname
    CHARACTER(*), PARAMETER :: Caller = 'CheckCircuitSources'

    ! The same two lists the assembly consults, in the same order. Note that the
    ! body force is hardwired to the first one there, so a source value given in
    ! "Body Force 2" is not seen - which this check therefore also reports.
    Params => CurrentModel % Solver % Values
    BF => NULL()
    IF( CurrentModel % NumberOfBodyForces > 0 ) BF => CurrentModel % BodyForces(1) % Values

    nMissing = 0

    DO p=1,CurrentModel % CircuitModel % n_Circuits
      Circuit => CurrentModel % CircuitModel % Circuits(p)

      DO i=1,Circuit % n
        sname = Circuit % Source(i)
        IF( LEN_TRIM(sname) == 0 ) CYCLE

        IF( Circuit % Harmonic ) THEN
          ! Either part is enough: giving only the real part is normal.
          FoundIt = SourcePresent(TRIM(sname)//' re') .OR. SourcePresent(TRIM(sname)//' im')
        ELSE
          FoundIt = SourcePresent(TRIM(sname))
        END IF

        IF( FoundIt ) THEN
          CALL Info(Caller,'Circuit '//I2S(p)//' source "'//TRIM(sname)//'" found',Level=8)
        ELSE
          nMissing = nMissing + 1
          CALL Warn(Caller,'Circuit '//I2S(p)//' names a source "'//TRIM(sname)//&
              '" that is in neither the circuit solver section nor "Body Force 1"!')
        END IF
      END DO
    END DO

    IF( nMissing > 0 ) THEN
      CALL Warn(Caller,I2S(nMissing)//' circuit source(s) will be taken as zero.')
    END IF

  CONTAINS

    FUNCTION SourcePresent(key) RESULT(yes)
      CHARACTER(LEN=*) :: key
      LOGICAL :: yes
      yes = ListCheckPresent(Params,key)
      IF( .NOT. yes .AND. ASSOCIATED(BF) ) yes = ListCheckPresent(BF,key)
    END FUNCTION SourcePresent

!------------------------------------------------------------------------------
  END SUBROUTINE CheckCircuitSources
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Reject the component definitions that the transient assembly cannot honour.
!>
!> A component whose elements come from "Master BCs" is assembled by the harmonic
!> path only: its AddComponentEquationsAndCouplings() sweeps the boundary
!> elements as well as the bulk ones, and Add_massive() carries the impedance
!> boundary terms ("Layer Electric Conductivity") that go with them. The
!> transient path sweeps bulk elements only and has no counterpart for those
!> terms, so such a component would contribute nothing at all while the matrix
!> structure pass - which does sweep the boundary elements - still reserves rows
!> for it. The result is a silently uncoupled component, so say no instead.
!------------------------------------------------------------------------------
  SUBROUTINE CheckTransientComponents()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    INTEGER :: p, CompInd
    CHARACTER(*), PARAMETER :: Caller = 'CheckTransientComponents'

    DO p=1,CurrentModel % CircuitModel % n_Circuits
      Circuit => CurrentModel % CircuitModel % Circuits(p)
      DO CompInd=1,Circuit % n_comp
        Comp => Circuit % Components(CompInd)
        CompParams => CurrentModel % Components(Comp % ComponentId) % Values
        IF(.NOT. ASSOCIATED(CompParams)) CYCLE

        ! Only when the boundaries really are the element association. If bodies
        ! are given too then AddComponentsToBodyLists() uses those and ignores
        ! the boundaries, which is a different (and merely confusing) matter.
        IF( ListCheckPresent(CompParams,'Body') ) CYCLE
        IF( ListCheckPresent(CompParams,'Master Bodies') ) CYCLE
        IF( .NOT. ListCheckPresent(CompParams,'Master BCs') ) CYCLE

        CALL Warn(Caller,'Component '//I2S(Comp % ComponentId)//&
            ' is defined through "Master BCs", which only the harmonic circuit '//&
            'solver assembles.')
        CALL Fatal(Caller,'Transient circuits do not support "Master BCs" for '//&
            'component '//I2S(Comp % ComponentId)//'!')
      END DO
    END DO
!------------------------------------------------------------------------------
  END SUBROUTINE CheckTransientComponents
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
!> Report the circuit model as it was actually resolved, once, after the
!> circuits have been read. Most of the ways a circuit definition goes wrong are
!> silent - a component whose "Master Bodies" match no body still assembles,
!> it just contributes nothing - so print what was resolved and warn about the
!> combinations that cannot be intended.
!------------------------------------------------------------------------------
  SUBROUTINE CircuitsSummary()
!------------------------------------------------------------------------------
    IMPLICIT NONE

    TYPE(Circuit_t), POINTER :: Circuit
    TYPE(Component_t), POINTER :: Comp
    TYPE(ValueList_t), POINTER :: CompParams
    TYPE(Element_t), POINTER :: Element
    TYPE(Variable_t), POINTER :: Wvar
    INTEGER :: p, CompInd, t, n, nElem, nBC, nSupp, dim
    LOGICAL :: Parallel, HaveW, CheckSupport
    CHARACTER(LEN=16) :: cType
    CHARACTER(LEN=8)  :: cSupp
    CHARACTER(LEN=12) :: cRes
    CHARACTER(LEN=11) :: cOwner
    ! One set of widths for the header and the rows so the columns line up.
    CHARACTER(*), PARAMETER :: HdrFmt = '(A6,2X,A16,A7,A7,A8,3A14,2X,A12,A11)'
    CHARACTER(*), PARAMETER :: RowFmt = '(I6,2X,A16,I7,I7,A8,3ES14.4,2X,A12,A11)'
    CHARACTER(*), PARAMETER :: Caller = 'CircuitsSummary'

    ! This early exit has to be taken by every partition or by none, because
    ! the element counts below are reduced with a collective. It is: the output
    ! level mask is set once from the sif in ModelDescription and is identical on
    ! all partitions - the non-root ones are silenced inside Info() through
    ! OutputPE, not through the mask. Keep it that way.
    IF( .NOT. InfoActive(5) ) RETURN

    dim = CoordinateSystemDimension()
    ! Element counts are partial sums only when the mesh is really split.
    Parallel = CircuitsPartitionedMesh()

    ! Probe the potential exactly as HasSupport() does, so the column reports what
    ! the assembly will really do. With no such field HasSupport() does not gate
    ! at all, so there is no support count to show. Quietly: this is a summary,
    ! and it is the assembly that gets to complain about a field it needs.
    Wvar => NULL()
    IF( dim == 3 ) CALL GetWPotentialVar(Wvar, Quiet=.TRUE.)
    HaveW = ASSOCIATED(Wvar)

    CALL Info(Caller,'Resolved circuit model:',Level=5)

    DO p=1,CurrentModel % CircuitModel % n_Circuits
      Circuit => CurrentModel % CircuitModel % Circuits(p)

      WRITE(Message,'(A,I0,A,I0,A,I0,A)') 'Circuit ',p,': ',Circuit % n, &
          ' variables, ',Circuit % n_comp,' components'
      CALL Info(Caller,Message,Level=5)

      IF( Circuit % n_comp == 0 ) CYCLE

      WRITE(Message,HdrFmt) 'comp','type            ','elems','bcs','Wsupp', &
          'ElArea','N_j','turns','resistance  ','  owner i/v'
      CALL Info(Caller,Message,Level=5)

      DO CompInd=1,Circuit % n_comp
        Comp => Circuit % Components(CompInd)

        cType = Comp % CoilType
        IF( LEN_TRIM(cType) == 0 ) cType = Comp % ComponentType

        ! Only these coil types are gated by HasSupport() in the assembly; the
        ! TRAFOLO flat wire and foil sheet types are gated like foil winding.
        CheckSupport = ( dim == 3 .AND. &
            ( Comp % CoilType == 'massive' .OR. Comp % CoilType == 'foil winding' .OR. &
            Comp % CoilType == 'flat wire' .OR. Comp % CoilType == 'foil sheet' ) )

        ! Straight off the lists built by BuildComponentElementLists(), so the
        ! numbers reported here are by construction the ones the assembly uses.
        nElem = SIZE(Comp % ElemIdx)
        nBC = SIZE(Comp % BCElemIdx)
        nSupp = 0
        IF( CheckSupport .AND. HaveW ) THEN
          DO t=1,nElem
            Element => GetActiveElement(Comp % ElemIdx(t))
            n = GetElementNOFNodes(Element)
            IF( HasSupport(Element,n) ) nSupp = nSupp + 1
          END DO
        END IF

        IF( Parallel ) THEN
          nElem = NINT( ParallelReduction( 1.0_dp*nElem ) )
          nBC   = NINT( ParallelReduction( 1.0_dp*nBC ) )
          nSupp = NINT( ParallelReduction( 1.0_dp*nSupp ) )
        END IF

        ! UseCoilResistance is only decided during assembly, so report the input
        ! that decides it rather than the flag itself.
        CompParams => CurrentModel % Components(Comp % ComponentId) % Values
        IF( ListCheckPresent(CompParams,'Resistance') ) THEN
          cRes = 'keyword'
        ELSE IF( IsLumpedComponent(Comp) ) THEN
          cRes = '-'
        ELSE IF( Comp % CoilType == 'massive' ) THEN
          ! A massive coil integrates a conductance, which CircuitsOutput then
          ! inverts to get something to report as a resistance.
          cRes = 'conductance'
        ELSE
          cRes = 'integrated'
        END IF

        ! Support is a property of the bulk elements, so with none of those there
        ! is nothing to report.
        IF( .NOT. CheckSupport .OR. nElem == 0 ) THEN
          cSupp = '       -'
        ELSE IF( .NOT. HaveW ) THEN
          cSupp = '     n/a'
        ELSE
          WRITE(cSupp,'(I8)') nSupp
        END IF

        WRITE(cOwner,'(I5,A,I0)') Comp % ivar % Owner,'/',Comp % vvar % Owner

        WRITE(Message,RowFmt) Comp % ComponentId, cType, nElem, nBC, cSupp, &
            Comp % ElArea, Comp % N_j, Comp % nofturns, cRes, cOwner
        CALL Info(Caller,Message,Level=5)

        ! A component that names bodies or boundaries but matches no element is
        ! always a mistake: the equations are assembled and couple to nothing.
        IF( nElem + nBC == 0 ) THEN
          IF( ASSOCIATED(Comp % BodyIds) .OR. ASSOCIATED(Comp % ElBoundaries) ) THEN
            CALL Warn(Caller,'Component '//I2S(Comp % ComponentId)//&
                ' is associated to bodies or boundaries but matches no element!')
          END IF
        ELSE IF( CheckSupport .AND. HaveW .AND. nElem > 0 .AND. nSupp == 0 ) THEN
          ! Only meaningful when there are bulk elements to have support in the
          ! first place - a component defined through "Master BCs" has none, and
          ! that is not an error.
          CALL Warn(Caller,'Component '//I2S(Comp % ComponentId)//' has '//&
              I2S(nElem)//' bulk elements but none with "W" support, so they will be skipped!')
        END IF

        IF( .NOT. IsLumpedComponent(Comp) .AND. nBC > 0 .AND. &
            .NOT. CurrentModel % CircuitModel % Harmonic ) THEN
          CALL Warn(Caller,'Component '//I2S(Comp % ComponentId)//&
              ' has boundary elements, but the transient assembly only visits bulk elements!')
        END IF
      END DO
    END DO

!------------------------------------------------------------------------------
  END SUBROUTINE CircuitsSummary
!------------------------------------------------------------------------------

END MODULE CircuitsMod

MODULE CircMatInitMod

  USE CircuitsMod
  USE CircuitUtils, ONLY: ComponentTerminalCoupled, GetTerminalTies, IsLumpedComponent
  IMPLICIT NONE

CONTAINS

!------------------------------------------------------------------------------
   SUBROUTINE SetCircuitsParallelInfo()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Matrix_t), POINTER :: CM
    TYPE(CircuitVariable_t), POINTER :: Cvar
    TYPE(Solver_t), POINTER :: ASolver
    TYPE(Circuit_t), POINTER :: Circuits(:)
    INTEGER :: i, nm, Circuit_tot_n, p, j, &
               RowId, nn, l, k, n_Circuits

    CM => CurrentModel % CircuitModel % CircuitMatrix
    ASolver => CurrentModel % CircuitModel % ASolver
    IF (.NOT.ASSOCIATED(ASolver)) CALL Fatal('SetCircuitsParallelInfo','ASolver not found!')
    nm = ASolver % Matrix % NumberOfRows
    Circuit_tot_n = CurrentModel % CircuitModel % Circuit_tot_n
    Circuits => CurrentModel % CircuitModel % Circuits
    n_Circuits = CurrentModel % CircuitModel % n_Circuits

    IF(.NOT.ASSOCIATED(CM % ParallelInfo)) THEN
      ALLOCATE(CM % ParallelInfo)
      ALLOCATE(CM % ParallelInfo % NeighbourList(nm+Circuit_tot_n))
      DO i=1,nm+Circuit_tot_n
        CM % ParallelInfo % NeighbourList(i) % Neighbours => Null()
      END DO
    END IF

    ! Every circuit row is shared by all partitions: the row is owned by
    ! Cvar % Owner and every other partition is listed as its neighbour. That is
    ! a safe over-estimate - a partition that never assembles into the row only
    ! contributes zeros - but it does make the circuit block dense in the
    ! communication pattern, so the cost grows with the number of partitions.
    !
    ! There used to be code here that tried to do better: for each circuit
    ! variable it swept the active elements with ElAssocToCvar(), counted the
    ! ones belonging to the variable's component, and did an MPI_ALLREDUCE to
    ! learn which partitions actually touch it. The result was then discarded by
    ! an unconditional "r_cnt = 1; nn = ParEnv % PEs ! for now" before it was
    ! ever read, so the neighbour lists have always been the all-partitions ones
    ! built below. The dead sweep has been removed - it cost
    ! n_circuit_variables element loops plus one collective each, per startup,
    ! for nothing.
    !
    ! To restore the intended behaviour, gather the per-variable element counts
    ! into one array and reduce them in a single collective, then let nn be the
    ! number of partitions with a non-zero count (forcing in the owner and the
    ! local partition, as the old code did) and filter the neighbour loops below
    ! on that count. ElAssocToCvar() is kept for that purpose.
    ! --------------------------------------------------------------------------
    nn = ParEnv % PEs

    DO p = 1,n_Circuits
      DO i=1,Circuits(p) % n
        Cvar => Circuits(p) % CircuitVariables(i)

        RowId = Cvar % ValueId + nm

        IF (Circuits(p) % Harmonic) THEN
          DO j=1,Cvar % Dofs
            IF(.NOT.ASSOCIATED(CM % ParallelInfo % NeighbourList(RowId+AddIndex(j-1))%Neighbours)) THEN
              ALLOCATE(CM % ParallelInfo % NeighbourList(RowId+AddIndex(j-1)) % Neighbours(nn))
              ALLOCATE(CM % ParallelInfo % NeighbourList(RowId+AddImIndex(j-1)) % Neighbours(nn))
            END IF
            CM % ParallelInfo % NeighbourList(RowId+AddIndex(j-1)) % Neighbours(1)   = CVar % Owner
            CM % ParallelInfo % NeighbourList(RowId+AddImIndex(j-1)) % Neighbours(1) = Cvar % Owner
            l = 1
            DO k=0,ParEnv % PEs-1
              IF(k==CVar % Owner) CYCLE
              l = l + 1
              CM % ParallelInfo % NeighbourList(RowId+AddIndex(j-1)) % Neighbours(l) = k
              CM % ParallelInfo % NeighbourList(RowId+AddImIndex(j-1)) % Neighbours(l) = k
            END DO
            CM % RowOwner(RowId + AddIndex(j-1))   = Cvar % Owner
            CM % RowOwner(RowId + AddImIndex(j-1)) = Cvar % Owner
          END DO
        ELSE
          DO j=1,Cvar % Dofs
            IF(.NOT.ASSOCIATED(CM % ParallelInfo % NeighbourList(RowId+j-1)%Neighbours)) THEN
              ALLOCATE(CM % ParallelInfo % NeighbourList(RowId+j-1) % Neighbours(nn))
            END IF
            CM % ParallelInfo % NeighbourList(RowId+j-1) % Neighbours(1) = CVar % Owner
            l = 1
            DO k=0,ParEnv % PEs-1
              IF(k==CVar % Owner) CYCLE
              l = l + 1
              CM % ParallelInfo % NeighbourList(RowId+j-1) % Neighbours(l) = k
            END DO
            CM % RowOwner(RowId+j-1) = Cvar % Owner
          END DO
        END IF
      END DO
    END DO


    IF ( parenv % mype==0 ) THEN
      DO i=1,parenv % pes
        CALL INFO('SetCircuitsParallelInfo','owners: '//i2s(i)//' '//i2s(count(cm % rowowner==i-1)), Level=9)
      END DO
    END IF
!------------------------------------------------------------------------------
   END SUBROUTINE SetCircuitsParallelInfo
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
   SUBROUTINE CountCmplxMatElement(Rows, Cnts, RowId, dofs)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Rows(:), Cnts(:)
    INTEGER :: RowId, dofs

    ! Matrix element structure:
    !
    ! Re -Im
    ! Im Re
    !
    ! First do Re -Im:
    ! ----------------
    Cnts(RowId) = Cnts(RowId) + 2 * dofs

    ! Then do Im Re:
    ! --------------
    Cnts(RowId+1) = Cnts(RowId+1) + 2 * dofs

!------------------------------------------------------------------------------
   END SUBROUTINE CountCmplxMatElement
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CountMatElement(Rows, Cnts, RowId, dofs, Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Rows(:), Cnts(:)
    INTEGER :: RowId, dofs
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (harm) THEN
      CALL CountCmplxMatElement(Rows, Cnts, RowId, dofs)
    ELSE
      Cnts(RowId) = Cnts(RowId) + dofs
    END IF

!------------------------------------------------------------------------------
   END SUBROUTINE CountMatElement
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CreateCmplxMatElement(Rows, Cols, Cnts, RowId, ColId)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: RowId, ColId

    ! Matrix element structure:
    !
    ! Re -Im
    ! Im Re
    !
    ! First do Re (0,0):
    ! ------------------
    Cols(Rows(RowId) + Cnts(RowId)) = ColId
    Cnts(RowId) = Cnts(RowId) + 1

    ! Then do -Im (0,1):
    ! ------------------
    Cols(Rows(RowId) + Cnts(RowId)) = ColId + 1
    Cnts(RowId) = Cnts(RowId) + 1

    ! Then do Re (1,0):
    ! -----------------
    Cols(Rows(RowId+1) + Cnts(RowId+1)) = ColId
    Cnts(RowId+1) = Cnts(RowId+1) + 1

    ! Then do Im (1,1):
    ! -----------------
    Cols(Rows(RowId+1) + Cnts(RowId+1)) = ColId + 1
    Cnts(RowId+1) = Cnts(RowId+1) + 1

!------------------------------------------------------------------------------
   END SUBROUTINE CreateCmplxMatElement
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CreateMatElement(Rows, Cols, Cnts, RowId, ColId, Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: RowId, ColId
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (harm) THEN
      CALL CreateCmplxMatElement(Rows, Cols, Cnts, RowId, ColId)
    ELSE
      Cols(Rows(RowId) + Cnts(RowId)) = ColId
      Cnts(RowId) = Cnts(RowId) + 1
    END IF

!------------------------------------------------------------------------------
   END SUBROUTINE CreateMatElement
!------------------------------------------------------------------------------


!------------------------------------------------------------------------------
   SUBROUTINE CountBasicCircuitEquations(Rows, Cnts)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuits(:)
    TYPE(CircuitVariable_t), POINTER :: Cvar
    INTEGER :: i, j, p, nm, RowId, n_Circuits
    LOGICAL :: Parallel
    INTEGER, POINTER :: Rows(:), Cnts(:)

    Circuits => CurrentModel % CircuitModel % Circuits
    n_Circuits = CurrentModel % CircuitModel % n_Circuits
    nm = CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows
    Parallel = CurrentModel % Solver % Parallel

    ! Basic circuit equations...
    ! ---------------------------
    DO p = 1,n_Circuits
      DO i=1,Circuits(p) % n
        Cvar => Circuits(p) % CircuitVariables(i)
        ! Guarded on Parallel exactly as AddBasicCircuitEquations() is. Without
        ! that guard a run with PEs > 1 but a non-parallel linear system - a
        ! replicated mesh, i.e. slices or parallel timestepping - created these
        ! rows only on the owning partition while every partition went on to
        ! assemble into them.
        IF( Parallel ) THEN
          ! Guarded on Parallel exactly as AddBasicCircuitEquations() is. Without
        ! that guard a run with PEs > 1 but a non-parallel linear system - a
        ! replicated mesh, i.e. slices or parallel timestepping - created these
        ! rows only on the owning partition while every partition went on to
        ! assemble into them.
        IF( Parallel ) THEN
          IF(Cvar % Owner /= ParEnv % myPE) CYCLE
        END IF
        END IF

        RowId = Cvar % ValueId + nm
        DO j=1,Circuits(p) % n
          IF(Cvar % A(j)/=0._dp.OR.Cvar % B(j)/=0._dp) &
             CALL CountMatElement(Rows, Cnts, RowId, 1)
        END DO
      END DO
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountBasicCircuitEquations
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CreateBasicCircuitEquations(Rows, Cols, Cnts)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuits(:)
    TYPE(CircuitVariable_t), POINTER :: Cvar
    INTEGER :: i, j, p, nm, RowId, ColId, n_Circuits
    LOGICAL :: Parallel
    INTEGER, POINTER :: Rows(:), Cols(:), Cnts(:)

    Circuits => CurrentModel % CircuitModel % Circuits
    n_Circuits = CurrentModel % CircuitModel % n_Circuits
    nm = CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows
    Parallel = CurrentModel % Solver % Parallel

    ! Basic circuit equations...
    ! ---------------------------
    DO p = 1,n_Circuits
      DO i=1,Circuits(p) % n
        Cvar => Circuits(p) % CircuitVariables(i)
        ! Guarded on Parallel exactly as AddBasicCircuitEquations() is. Without
        ! that guard a run with PEs > 1 but a non-parallel linear system - a
        ! replicated mesh, i.e. slices or parallel timestepping - created these
        ! rows only on the owning partition while every partition went on to
        ! assemble into them.
        IF( Parallel ) THEN
          IF(Cvar % Owner /= ParEnv % myPE) CYCLE
        END IF

        RowId = Cvar % ValueId + nm
        DO j=1,Circuits(p) % n
          IF(Cvar % A(j)/=0._dp .OR. Cvar % B(j)/=0._dp) THEN
            ColId = Circuits(p) % CircuitVariables(j) % ValueId + nm
            CALL CreateMatElement(Rows, Cols, Cnts, RowId, ColId)
          END IF
        END DO
      END DO
    END DO

!------------------------------------------------------------------------------
   END SUBROUTINE CreateBasicCircuitEquations
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CountComponentEquations(Rows, Cnts, Done, dofsdone)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuits(:)
    TYPE(CircuitVariable_t), POINTER :: Cvar
    TYPE(Solver_t), POINTER :: ASolver
    TYPE(Element_t), POINTER :: Element
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: i, j, p, nm, nn, nd, &
               RowId, ColId, n_Circuits, &
               CompInd, q, qi
    INTEGER, POINTER :: Rows(:), Cnts(:)
    LOGICAL :: dofsdone
    LOGICAL(KIND=1) :: Done(:)

    Circuits => CurrentModel % CircuitModel % Circuits
    n_Circuits = CurrentModel % CircuitModel % n_Circuits
    Asolver => CurrentModel % CircuitModel % ASolver
    nm = Asolver % Matrix % NumberOfRows
    DO p=1,n_Circuits
      DO CompInd=1,Circuits(p) % n_comp
        Done = .FALSE.
        Comp => Circuits(p) % Components(CompInd)
        Cvar => Comp % vvar
        RowId = Cvar % ValueId + nm
        ColId = Cvar % ValueId + nm
        IF (IsLumpedComponent(Comp)) THEN
            CALL CountMatElement(Rows, Cnts, RowId, 1)
            CALL CountMatElement(Rows, Cnts, RowId, 1)
            CYCLE
        ELSE
          SELECT CASE (Comp % CoilType)
          CASE('stranded')
             CALL CountMatElement(Rows, Cnts, RowId, 1)
             CALL CountMatElement(Rows, Cnts, RowId, 1)
          CASE('massive')
             CALL CountMatElement(Rows, Cnts, RowId, 1)
             CALL CountMatElement(Rows, Cnts, RowId, 1)
          CASE('foil winding')
            ! V = V0 + V1*alpha + V2*alpha^2 + ...
            CALL CountMatElement(Rows, Cnts, RowId, Cvar % dofs)

            ! Circuit eqns for the pdofs:
            ! I(Vj) - I = 0
            ! ------------------------------------
            DO j=1, Cvar % pdofs
              CALL CountMatElement(Rows, Cnts, RowId + AddIndex(j), Cvar % dofs)
            END DO
          CASE('flat wire')
            ! V - sum_k V_k = 0
            CALL CountMatElement(Rows, Cnts, RowId, Cvar % dofs)
            ! cell rows: (V_k, V_k) and (V_k, I)
            DO j=1, Cvar % pdofs
              CALL CountMatElement(Rows, Cnts, RowId + AddIndex(j), 2)
            END DO
          CASE('foil sheet')
            ! V - sum_k m_k V_k = 0
            CALL CountMatElement(Rows, Cnts, RowId, 1 + Comp % nCells)
            DO j=1, Comp % nCells
              ! cell row: (V_k, I) and one (V_k, c) per strand of the turn
              CALL CountMatElement(Rows, Cnts, RowId + AddIndex(j), &
                  1 + Comp % nSublayers * Comp % nSegments)
            END DO
            DO j=Comp % nCells + 1, Cvar % pdofs
              ! strand row: (c_kj, c_kj) and (c_kj, V_k)
              CALL CountMatElement(Rows, Cnts, RowId + AddIndex(j), 2)
            END DO
          END SELECT
        END IF

        IF (TerminalCoupledComp(Comp)) THEN
          CALL CountAndCreateTerminals(Comp, Rows, Cnts)
          CYCLE
        END IF

!        temp = SUM(Cnts)
!print *, "Active elements", ParEnv % Mype, ":", GetNOFActive()
        ! The component's own element lists, walked backwards, so the structure
        ! is created in exactly the order the assembly fills it. See
        ! BuildComponentElementLists().
        DO qi=SIZE(Comp % ElemIdx),1,-1
          Element => GetActiveElement(Comp % ElemIdx(qi))
          CALL CountComponentElements(Element, Comp, RowId, Rows, Cnts, Done, dofsdone)
        END DO

        DO qi=SIZE(Comp % BCElemIdx),1,-1
          Element => GetBoundaryElement(Comp % BCElemIdx(qi))
          CALL CountComponentElements(Element, Comp, RowId, Rows, Cnts, Done, dofsdone)
        END DO
!        Comp % nofcnts = SUM(Cnts) - temp
!        print *, ParEnv % Mype, "CompInd:", CompInd, "Comp % nofcnts", Comp % nofcnts
      END DO
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountComponentEquations
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CreateComponentEquations(Rows, Cols, Cnts, Done, dofsdone)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Circuit_t), POINTER :: Circuits(:)
    TYPE(CircuitVariable_t), POINTER :: Cvar
    TYPE(Solver_t), POINTER :: ASolver
    TYPE(Element_t), POINTER :: Element
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: i, j, jj, ll, p, nm, nn, nd, &
               VvarId, IvarId, n_Circuits, &
               CompInd, q, qi
    INTEGER, POINTER :: Rows(:), Cols(:), Cnts(:)
    LOGICAL :: dofsdone
    LOGICAL(KIND=1) :: Done(:)

    Circuits => CurrentModel % CircuitModel % Circuits
    n_Circuits = CurrentModel % CircuitModel % n_Circuits
    Asolver => CurrentModel % CircuitModel % ASolver
    nm = Asolver % Matrix % NumberOfRows

    DO p=1,n_Circuits
      DO CompInd = 1, Circuits(p) % n_comp
        Done = .FALSE.
        Comp => Circuits(p) % Components(CompInd)
        Cvar => Comp % vvar
        VvarId = Comp % vvar % ValueId + nm
        IvarId = Comp % ivar % ValueId + nm

        IF (IsLumpedComponent(Comp)) THEN
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, IvarId)
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId)
            CYCLE
        ELSE
          SELECT CASE (Comp % CoilType)
          CASE('stranded')
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, IvarId)
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId)
          CASE('massive')
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, IvarId)
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId)
          CASE('foil winding')
            DO j=0, Cvar % pdofs
              ! V = V0 + V1*alpha + V2*alpha^2 + ...
              CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId + AddIndex(j))
              IF (j/=0) THEN
                ! Circuit eqns for the pdofs:
                ! I(Vi) - I = 0
                ! ------------------------------------
                CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(j), IvarId)
                DO jj = 1, Cvar % pdofs
                    CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(j), VvarId + AddIndex(jj))
                END DO
              END IF
            END DO
          CASE('flat wire')
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId)
            DO j=1, Cvar % pdofs
              CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId + AddIndex(j))
              CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(j), IvarId)
              CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(j), VvarId + AddIndex(j))
            END DO
          CASE('foil sheet')
            CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId)
            DO j=1, Comp % nCells
              CALL CreateMatElement(Rows, Cols, Cnts, VvarId, VvarId + AddIndex(j))
              CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(j), IvarId)
              DO ll=(j-1)*Comp % nSublayers + 1, j*Comp % nSublayers
                DO jj=1, Comp % nSegments
                  i = FoilSheetStrandDof(Comp % nCells, Comp % nSegments, ll, jj)
                  ! cell current balance and the strand equation
                  CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(j), VvarId + AddIndex(i))
                  CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(i), VvarId + AddIndex(j))
                  CALL CreateMatElement(Rows, Cols, Cnts, VvarId + AddIndex(i), VvarId + AddIndex(i))
                END DO
              END DO
            END DO
          END SELECT
        END IF

        IF (TerminalCoupledComp(Comp)) THEN
          CALL CountAndCreateTerminals(Comp, Rows, Cnts, Cols)
          CYCLE
        END IF

!        temp = SUM(Cnts)
!print *, "Active elements ", ParEnv % Mype, ":", GetNOFActive()
        ! As in CountComponentEquations, and it has to match it exactly.
        DO qi=SIZE(Comp % ElemIdx),1,-1
          Element => GetActiveElement(Comp % ElemIdx(qi))
          CALL CreateComponentElements(Element, Comp, VvarId, IvarId, Rows, Cols, Cnts, Done, dofsdone)
        END DO

        DO qi=SIZE(Comp % BCElemIdx),1,-1
          Element => GetBoundaryElement(Comp % BCElemIdx(qi))
          CALL CreateComponentElements(Element, Comp, VvarId, IvarId, Rows, Cols, Cnts, Done, dofsdone)
        END DO
!        Comp % nofcnts = SUM(Cnts) - temp
!        print *, ParEnv % Mype, "CompInd:", CompInd, "Coil Type:", Comp % CoilType, &
!                 "Comp % BodyId:", Comp % BodyId, "Comp % nofcnts", Comp % nofcnts

      END DO
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CreateComponentEquations
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   FUNCTION TerminalCoupledComp(Comp) RESULT(Coupled)
!------------------------------------------------------------------------------
    TYPE(Component_t), POINTER :: Comp
    LOGICAL :: Coupled
    Coupled = .FALSE.
    IF (Comp % CoilType /= 'massive') RETURN
    Coupled = ComponentTerminalCoupled(CurrentModel % Components(Comp % ComponentId) % Values)
!------------------------------------------------------------------------------
   END FUNCTION TerminalCoupledComp
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Pattern of a terminal-coupled component. Every terminal dof meets the circuit
!> potential it is tied to; the row that takes the current into a terminal meets
!> every dof that the field matrix couples to the terminal, and for the dofs of a
!> terminal the circuit potential.
!------------------------------------------------------------------------------
   SUBROUTINE CountAndCreateTerminals(Comp, Rows, Cnts, Cols)
!------------------------------------------------------------------------------
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: Rows(:), Cnts(:)
    INTEGER, OPTIONAL :: Cols(:)
    INTEGER :: nm

    nm = CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows
    CALL Potential(Comp % PlusDofs, Comp % PlusVar)
    CALL Potential(Comp % MinusDofs, Comp % MinusVar)
    CALL Current(Comp % PlusDofs, Comp % vvar)
    IF (ASSOCIATED(Comp % MinusKcl)) CALL Current([Comp % PlusDofs, Comp % MinusDofs], Comp % MinusKcl)

  CONTAINS

    SUBROUTINE Potential(Dofs, Pot)
      INTEGER :: Dofs(:), l
      TYPE(CircuitVariable_t), POINTER :: Pot
      IF (.NOT. ASSOCIATED(Pot)) RETURN
      DO l = 1, SIZE(Dofs)
        CALL Reserve(2*Dofs(l)-1, Pot % ValueId + nm)
      END DO
    END SUBROUTINE Potential

    SUBROUTINE Current(Dofs, Kcl)
      INTEGER :: Dofs(:)
      TYPE(CircuitVariable_t), POINTER :: Kcl
      TYPE(Matrix_t), POINTER :: A
      LOGICAL, ALLOCATABLE :: Done(:)
      INTEGER, ALLOCATABLE :: Tie(:)
      REAL(KIND=dp), ALLOCATABLE :: Factor(:)
      TYPE(Component_t), POINTER :: Other
      INTEGER :: l, k, s, p, c

      A => CurrentModel % CircuitModel % ASolver % Matrix
      ALLOCATE(Done(A % NumberOfRows + CurrentModel % CircuitModel % Circuit_tot_n))
      ALLOCATE(Tie(A % NumberOfRows / 2), Factor(A % NumberOfRows / 2))
      CALL GetTerminalTies(CurrentModel % CircuitModel, Tie, Factor)
      Done = .FALSE.
      ! Every partition reserves the potentials of all terminals, also those it has no dofs
      ! of: the circuit preconditioner gathers them at the owner of the row.
      DO p = 1, CurrentModel % CircuitModel % n_Circuits
        DO c = 1, CurrentModel % CircuitModel % Circuits(p) % n_comp
          Other => CurrentModel % CircuitModel % Circuits(p) % Components(c)
          IF (ASSOCIATED(Other % PlusVar)) CALL Once(Done, Kcl % ValueId + nm, Other % PlusVar % ValueId + nm)
          IF (ASSOCIATED(Other % MinusVar)) CALL Once(Done, Kcl % ValueId + nm, Other % MinusVar % ValueId + nm)
        END DO
      END DO
      DO l = 1, SIZE(Dofs)
        DO k = A % Rows(2*Dofs(l)-1), A % Rows(2*Dofs(l))-1
          IF (MOD(A % Cols(k), 2) == 0) CYCLE
          s = (A % Cols(k) + 1) / 2
          IF (Tie(s) < 0) CYCLE
          IF (Tie(s) > 0) THEN
            s = Tie(s) + nm
          ELSE
            s = 2*s - 1
          END IF
          CALL Once(Done, Kcl % ValueId + nm, s)
        END DO
      END DO
    END SUBROUTINE Current

    SUBROUTINE Once(Done, Row, Col)
      LOGICAL :: Done(:)
      INTEGER :: Row, Col
      IF (Done(Col)) RETURN
      Done(Col) = .TRUE.
      CALL Reserve(Row, Col)
    END SUBROUTINE Once

    SUBROUTINE Reserve(Row, Col)
      INTEGER :: Row, Col
      IF (PRESENT(Cols)) THEN
        CALL CreateMatElement(Rows, Cols, Cnts, Row, Col, .TRUE.)
      ELSE
        CALL CountMatElement(Rows, Cnts, Row, 1, .TRUE.)
      END IF
    END SUBROUTINE Reserve
!------------------------------------------------------------------------------
   END SUBROUTINE CountAndCreateTerminals
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CountComponentElements(Element, Comp, RowId, Rows, Cnts, Done, dofsdone)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: nn, nd, RowId
    TYPE(Solver_t), POINTER :: ASolver
    INTEGER, POINTER :: Rows(:), Cnts(:)
    LOGICAL(KIND=1) :: Done(:)
    LOGICAL :: dofsdone

    IF (ElAssocToComp(Element, Comp)) THEN
      Asolver => CurrentModel % CircuitModel % ASolver
      nn = GetElementNOFNodes(Element)
      nd = GetElementNOFDOFs(Element,ASolver)
      SELECT CASE (Comp % CoilType)
      CASE('stranded')
        CALL CountAndCreateStranded(Element,nn,nd,RowId,Cnts,Done,Rows)
      CASE('massive')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateMassive(Element,nn,nd,RowId,Cnts,Done,Rows)
        END IF
     CASE('foil winding')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateFoilWinding(Element,nn,nd,Comp,Cnts,Done,Rows)
        END IF
     CASE('flat wire')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateFlatWire(Element,nn,nd,Comp,Cnts,Done,Rows)
        END IF
     CASE('foil sheet')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateFoilSheet(Element,nn,nd,Comp,Cnts,Rows)
        END IF
      END SELECT
    END IF
!------------------------------------------------------------------------------
   END SUBROUTINE CountComponentElements
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CreateComponentElements(Element, Comp, VvarId, IvarId, Rows, Cols, Cnts, Done, dofsdone)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    TYPE(Component_t), POINTER :: Comp
    TYPE(Solver_t), POINTER :: ASolver
    INTEGER :: nn, nd, VvarId, IvarId
    INTEGER, POINTER :: Rows(:), Cols(:), Cnts(:)
    LOGICAL(KIND=1) :: Done(:)
    LOGICAL :: dofsdone

    IF (ElAssocToComp(Element, Comp)) THEN
      Asolver => CurrentModel % CircuitModel % ASolver
      nn = GetElementNOFNodes(Element)
      nd = GetElementNOFDOFs(Element,ASolver)
      SELECT CASE (Comp % CoilType)
      CASE('stranded')
        CALL CountAndCreateStranded(Element,nn,nd,VvarId,Cnts,Done,Rows,Cols,IvarId)
      CASE('massive')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateMassive(Element,nn,nd,VvarId,Cnts,Done,Rows,Cols=Cols)
        END IF
     CASE('foil winding')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateFoilWinding(Element,nn,nd,Comp,Cnts,Done,Rows,Cols=Cols)
        END IF
     CASE('flat wire')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateFlatWire(Element,nn,nd,Comp,Cnts,Done,Rows,Cols=Cols)
        END IF
     CASE('foil sheet')
        IF (HasSupport(Element,nn)) THEN
          CALL CountAndCreateFoilSheet(Element,nn,nd,Comp,Cnts,Rows,Cols=Cols)
        END IF
      END SELECT
    END IF
!------------------------------------------------------------------------------
   END SUBROUTINE CreateComponentElements
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CountAndCreateStranded(Element,nn,nd,i,Cnts,Done,Rows,Cols,Jsind,Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t) :: Element
    INTEGER :: nn, nd, ncdofs1, ncdofs2, dim
    OPTIONAL :: Cols
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: p,i,j,k,Indexes(nd)
    INTEGER, OPTIONAL :: Jsind
    INTEGER, POINTER :: PS(:)
    LOGICAL(KIND=1) :: Done(:)
    INTEGER :: MyGen = -1
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm
    SAVE dim, MyGen

    IF (MyGen /= CircuitsGeneration()) THEN
      MyGen = CircuitsGeneration()
      dim = CoordinateSystemDimension()
    END IF

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF


    IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel % ASolver) ) CALL Fatal ('CountAndCreateStranded','ASolver not found!')
    PS => CurrentModel % CircuitModel % ASolver % Variable % Perm

    nd = GetElementDOFs(Indexes,Element,CurrentModel % CircuitModel % ASolver)
    IF(dim==2) THEN
      ncdofs1=1
      ncdofs2=nd
    ELSE IF(dim==3) THEN
      ncdofs1=nn+1
      ncdofs2=nd
    END IF

    DO p=ncdofs1,ncdofs2
      j = Indexes(p)

      IF( ASSOCIATED( CurrentModel % Mesh % PeriodicPerm ) ) THEN
        ! If we have periodicity eliminated only flag the master in Done
        k = CurrentModel % Mesh % PeriodicPerm(j)
        IF( k > 0 ) j = k
      END IF

      IF(.NOT.Done(j)) THEN
        Done(j) = .TRUE.
        j = PS(j)
        IF (harm) j = ReIndex(j)
        IF(PRESENT(Cols)) THEN
          CALL CreateMatElement(Rows, Cols, Cnts, i, j, harm)
          CALL CreateMatElement(Rows, Cols, Cnts, j, Jsind, harm)
!         CALL CreateMatElement(Rows, Cols, Cnts, j, Jsind)
        ELSE
          CALL CountMatElement(Rows, Cnts, i, 1, harm)
          CALL CountMatElement(Rows, Cnts, j, 1, harm)
!         CALL CountMatElement(Rows, Cnts, j, 1)
        END IF
      END IF
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountAndCreateStranded
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
   SUBROUTINE CountAndCreateMassive(Element,nn,nd,i,Cnts,Done,Rows,Cols,Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t) :: Element
    INTEGER :: nn, nd, ncdofs1, ncdofs2, dim
    OPTIONAL :: Cols
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: p,i,j,k,Indexes(nd)
    INTEGER, POINTER :: PS(:)
    LOGICAL(KIND=1) :: Done(:)
    INTEGER :: MyGen = -1
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm
    SAVE dim, MyGen

    IF (MyGen /= CircuitsGeneration()) THEN
      MyGen = CircuitsGeneration()
      dim = CoordinateSystemDimension()
    END IF

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel % ASolver) ) CALL Fatal ('CountAndCreateMassive','ASolver not found!')
    PS => CurrentModel % CircuitModel % ASolver % Variable % Perm
    nd = GetElementDOFs(Indexes,Element,CurrentModel % CircuitModel % ASolver)
    IF(dim==2) THEN
      ncdofs1=1
      ncdofs2=nd
    ELSE IF(dim==3) THEN
      ncdofs1=nn+1
      ncdofs2=nd
    END IF
    DO p=ncdofs1,ncdofs2
      j = Indexes(p)

      IF( ASSOCIATED( CurrentModel % Mesh % PeriodicPerm ) ) THEN
        ! If we have periodicity eliminated only flag the master in Done
        k = CurrentModel % Mesh % PeriodicPerm(j)
        IF( k > 0 ) j = k
      END IF

      IF(.NOT.Done(j)) THEN
        Done(j) = .TRUE.
        j = PS(j)
        IF (harm) j = ReIndex(j)
        IF(PRESENT(Cols)) THEN
          CALL CreateMatElement(Rows, Cols, Cnts, i, j, harm)
          CALL CreateMatElement(Rows, Cols, Cnts, j, i, harm)
        ELSE
          CALL CountMatElement(Rows, Cnts, i, 1, harm)
          CALL CountMatElement(Rows, Cnts, j, 1, harm)
        END IF
      END IF
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountAndCreateMassive
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
    SUBROUTINE CountAndCreateFoilWinding(Element,nn,nd,Comp,Cnts,Done,Rows,Cols,Harmonic)
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Element_t) :: Element
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: nn, nd, ncdofs, dim
    OPTIONAL :: Cols
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: Indexes(nd)
    INTEGER :: p,j,q,vpolord,vpolordtest,vpolord_tot,&
      dofId,dofIdtest,vvarId, nm, ni, qn
    LOGICAL :: dofsdone
    INTEGER :: MyGen = -1
    INTEGER, POINTER :: PS(:)
    LOGICAL(KIND=1) :: Done(:)
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm, ConstraintActive, Found
    SAVE dim, MyGen

    IF (MyGen /= CircuitsGeneration()) THEN
      MyGen = CircuitsGeneration()
      dim = CoordinateSystemDimension()
    END IF

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel % ASolver) ) CALL Fatal ('CountAndCreateFoilWinding','ASolver not found!')
    PS => CurrentModel % CircuitModel % ASolver % Variable % Perm
    nd = GetElementDOFs(Indexes,Element,CurrentModel % CircuitModel % ASolver)
    nm = CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows

    ncdofs=nd
    IF (dim == 3) ncdofs=nd-nn

    vvarId = Comp % vvar % ValueId
    vpolord_tot = Comp % vvar % pdofs - 1

    ! DEV-1491: reserve room for the nodal (scalar potential) couplings added by
    ! Add_foil_winding when the component activates the constraint equation.
    ! Why: without them the circuit source lives in the edge rows only and the
    ! DC (omega=0) system is inconsistent -> the linear solver floors. Before:
    ! only edge dofs were counted/created here. Limitation: gated exactly like
    ! the assembly (same keyword, 3D only), otherwise the counting pass and the
    ! creation pass disagree and Circuits_MatrixInit aborts.
    ConstraintActive = .FALSE.
    IF (dim == 3) ConstraintActive = ListGetLogical( &
        CurrentModel % Components(Comp % ComponentId) % Values, 'Activate Constraint', Found)

    DO vpolordtest=0,vpolord_tot ! V'(alpha)
      dofIdtest = AddIndex(vpolordtest + 1) + vvarId
      DO vpolord = 0, vpolord_tot ! V(alpha)
        dofId = AddIndex(vpolord + 1) + vvarId
        IF (PRESENT(Cols)) THEN
          CALL CreateMatElement(Rows, Cols, Cnts, dofIdtest+nm, dofId+nm, harm)
        ELSE
          CALL CountMatElement(Rows, Cnts, dofIdtest+nm, 1, harm)
        END IF
      END DO

      DO j=1,ncdofs
        q=j
        IF (dim == 3) q=q+nn
        IF (PRESENT(Cols)) THEN
          q = PS(Indexes(q))
          IF (harm) q = ReIndex(q)
          CALL CreateMatElement(Rows, Cols, Cnts, dofIdtest+nm, q, harm)
        ELSE
          CALL CountMatElement(Rows, Cnts, dofIdtest+nm, 1, harm)
        END IF
      END DO

      IF (ConstraintActive) THEN
        DO ni=1,nn
          IF (PRESENT(Cols)) THEN
            qn = PS(Indexes(ni))
            IF (harm) qn = ReIndex(qn)
            CALL CreateMatElement(Rows, Cols, Cnts, dofIdtest+nm, qn, harm)
          ELSE
            CALL CountMatElement(Rows, Cnts, dofIdtest+nm, 1, harm)
          END IF
        END DO
      END IF
    END DO

    DO vpolord = 0, vpolord_tot ! V(alpha)
      dofId = AddIndex(vpolord + 1) + vvarId
      DO j=1,ncdofs
        q=j
        IF (dim == 3) q=q+nn
        q = PS(Indexes(q))
        IF (harm) q = ReIndex(q)
        IF (PRESENT(Cols)) THEN
          CALL CreateMatElement(Rows, Cols, Cnts, q, dofId+nm, harm)
        ELSE
          CALL CountMatElement(Rows, Cnts, q, 1, harm)
        END IF
      END DO

      IF (ConstraintActive) THEN
        DO ni=1,nn
          qn = PS(Indexes(ni))
          IF (harm) qn = ReIndex(qn)
          IF (PRESENT(Cols)) THEN
            CALL CreateMatElement(Rows, Cols, Cnts, qn, dofId+nm, harm)
          ELSE
            CALL CountMatElement(Rows, Cnts, qn, 1, harm)
          END IF
        END DO
      END IF
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountAndCreateFoilWinding
!------------------------------------------------------------------------------





!------------------------------------------------------------------------------
!> Matrix structure of the flat wire couplings: every cell voltage row that the
!> element can touch couples with the edge dofs of the element and vice versa.
!------------------------------------------------------------------------------
  SUBROUTINE CountAndCreateFlatWire(Element,nn,nd,Comp,Cnts,Done,Rows,Cols,Harmonic)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: nn, nd
    OPTIONAL :: Cols
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: Indexes(nd)
    INTEGER :: j, q, k, ks, ka, ks1, ks2, ka1, ka2, dofId, vvarId, nm, ncdofs, ni, qn
    INTEGER, POINTER :: PS(:)
    LOGICAL(KIND=1) :: Done(:)
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm, ConstraintActive, Found
    REAL(KIND=dp) :: sStack(nn), sAcross(nn)

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel % ASolver) ) CALL Fatal ('CountAndCreateFlatWire','ASolver not found!')
    IF (CoordinateSystemDimension() /= 3) CALL Fatal('CountAndCreateFlatWire','Flat wire is implemented only in 3D!')
    PS => CurrentModel % CircuitModel % ASolver % Variable % Perm
    nd = GetElementDOFs(Indexes,Element,CurrentModel % CircuitModel % ASolver)
    nm = CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows
    ncdofs = nd - nn
    vvarId = Comp % vvar % ValueId

    ! DEV-1491: reserve room for the nodal (scalar potential) couplings added by
    ! Add_flat_wire when the component activates the constraint equation. See the
    ! comment in CountAndCreateFoilWinding; the gate must match the assembly
    ! exactly or Circuits_MatrixInit aborts on an element-count mismatch.
    ConstraintActive = ListGetLogical( &
        CurrentModel % Components(Comp % ComponentId) % Values, 'Activate Constraint', Found)

    CALL GetFlatWireLocalFields(Comp % StackAlongAlpha, Element, nn, sStack, sAcross)

    ! Cells the element can touch: the nodal range plus one cell of margin
    ! for higher order elements and cell edges cutting through elements.
    ks1 = MAX(1, FLOOR(MINVAL(sStack) * Comp % nStack))
    ks2 = MIN(Comp % nStack, FLOOR(MAXVAL(sStack) * Comp % nStack) + 2)
    ka1 = MAX(1, FLOOR(MINVAL(sAcross) * Comp % nAcross))
    ka2 = MIN(Comp % nAcross, FLOOR(MAXVAL(sAcross) * Comp % nAcross) + 2)

    DO ks = ks1, ks2
      DO ka = ka1, ka2
        k = (ks-1) * Comp % nAcross + ka
        dofId = AddIndex(k, harm) + vvarId
        DO j=1,ncdofs
          q = PS(Indexes(j+nn))
          IF (harm) q = ReIndex(q)
          IF (PRESENT(Cols)) THEN
            CALL CreateMatElement(Rows, Cols, Cnts, dofId+nm, q, harm)
            CALL CreateMatElement(Rows, Cols, Cnts, q, dofId+nm, harm)
          ELSE
            CALL CountMatElement(Rows, Cnts, dofId+nm, 1, harm)
            CALL CountMatElement(Rows, Cnts, q, 1, harm)
          END IF
        END DO

        IF (ConstraintActive) THEN
          DO ni=1,nn
            qn = PS(Indexes(ni))
            IF (harm) qn = ReIndex(qn)
            IF (PRESENT(Cols)) THEN
              CALL CreateMatElement(Rows, Cols, Cnts, dofId+nm, qn, harm)
              CALL CreateMatElement(Rows, Cols, Cnts, qn, dofId+nm, harm)
            ELSE
              CALL CountMatElement(Rows, Cnts, dofId+nm, 1, harm)
              CALL CountMatElement(Rows, Cnts, qn, 1, harm)
            END IF
          END DO
        END IF
      END DO
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountAndCreateFlatWire
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
!> Matrix structure of the foil sheet couplings: every strand current row c_kj
!> the element can touch couples with the edge dofs of the element and vice
!> versa. The circuit-internal couplings (c_kj with V_k and with itself) are
!> created once per component in CreateComponentEquations.
!------------------------------------------------------------------------------
  SUBROUTINE CountAndCreateFoilSheet(Element,nn,nd,Comp,Cnts,Rows,Cols,Harmonic)
!------------------------------------------------------------------------------
    USE CircuitUtils
    IMPLICIT NONE
    TYPE(Element_t), POINTER :: Element
    TYPE(Component_t), POINTER :: Comp
    INTEGER :: nn, nd
    OPTIONAL :: Cols
    INTEGER :: Rows(:), Cols(:), Cnts(:)
    INTEGER :: Indexes(nd)
    INTEGER :: j, q, k, ks, ka, ks1, ks2, ka1, ka2, dofId, vvarId, nm, ncdofs
    INTEGER, POINTER :: PS(:)
    LOGICAL, OPTIONAL :: Harmonic
    LOGICAL :: harm
    REAL(KIND=dp) :: sStack(nn), sAcross(nn)

    IF (.NOT. PRESENT(Harmonic)) THEN
      harm = CurrentModel % CircuitModel % Harmonic
    ELSE
      harm = Harmonic
    END IF

    IF (.NOT. ASSOCIATED(CurrentModel % CircuitModel % ASolver) ) CALL Fatal ('CountAndCreateFoilSheet','ASolver not found!')
    IF (CoordinateSystemDimension() /= 3) CALL Fatal('CountAndCreateFoilSheet','Foil sheet is implemented only in 3D!')
    PS => CurrentModel % CircuitModel % ASolver % Variable % Perm
    nd = GetElementDOFs(Indexes,Element,CurrentModel % CircuitModel % ASolver)
    nm = CurrentModel % CircuitModel % ASolver % Matrix % NumberOfRows
    ncdofs = nd - nn
    vvarId = Comp % vvar % ValueId

    CALL GetFlatWireLocalFields(Comp % StackAlongAlpha, Element, nn, sStack, sAcross)

    ! Strands the element can touch: the nodal range plus one cell of margin
    ! for higher order elements and strand borders cutting through elements.
    CALL FoilSheetBandRange(Comp % nCells, Comp % nSublayers, Comp % FillFactor, &
        MINVAL(sStack), MAXVAL(sStack), ks1, ks2)
    ka1 = MAX(1, FLOOR(MINVAL(sAcross) * Comp % nSegments))
    ka2 = MIN(Comp % nSegments, FLOOR(MAXVAL(sAcross) * Comp % nSegments) + 2)

    DO ks = ks1, ks2
      DO ka = ka1, ka2
        k = FoilSheetStrandDof(Comp % nCells, Comp % nSegments, ks, ka)
        dofId = AddIndex(k, harm) + vvarId
        DO j=1,ncdofs
          q = PS(Indexes(j+nn))
          IF (harm) q = ReIndex(q)
          IF (PRESENT(Cols)) THEN
            CALL CreateMatElement(Rows, Cols, Cnts, dofId+nm, q, harm)
            CALL CreateMatElement(Rows, Cols, Cnts, q, dofId+nm, harm)
          ELSE
            CALL CountMatElement(Rows, Cnts, dofId+nm, 1, harm)
            CALL CountMatElement(Rows, Cnts, q, 1, harm)
          END IF
        END DO
      END DO
    END DO
!------------------------------------------------------------------------------
   END SUBROUTINE CountAndCreateFoilSheet
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
  SUBROUTINE Circuits_MatrixInit()
!------------------------------------------------------------------------------
    IMPLICIT NONE
    TYPE(Matrix_t), POINTER :: CM
    TYPE(Solver_t), POINTER :: ASolver
    INTEGER, POINTER :: PS(:), Cnts(:)
    INTEGER, POINTER CONTIG :: Rows(:), Cols(:)
    INTEGER :: nm, Circuit_tot_n, n, i
    LOGICAL :: dofsdone
    LOGICAL(KIND=1), ALLOCATABLE :: Done(:)
    REAL(KIND=dp), POINTER CONTIG :: Values(:)
    LOGICAL :: Parallel, Found

    ASolver => CurrentModel % CircuitModel % ASolver
    IF (.NOT.ASSOCIATED(ASolver)) CALL Fatal('Circuits_MatrixInit','ASolver not found!')
    Circuit_tot_n = CurrentModel % CircuitModel % Circuit_tot_n

    ! Initialize Circuit matrix:
    ! -----------------------------
    PS => Asolver % Variable % Perm
    nm =  Asolver % Matrix % NumberOfRows

    CM => AllocateMatrix()
    CurrentModel % CircuitModel % CircuitMatrix=>CM

    CM % Format = MATRIX_CRS
    Asolver % Matrix % AddMatrix => CM
    ALLOCATE(CM % RHS(nm + Circuit_tot_n)); CM % RHS=0._dp

    CM % NumberOfRows = nm + Circuit_tot_n

    n = CM % NumberOfRows

    ALLOCATE(Rows(n+1), Cnts(n)); Rows=0; Cnts=0
    ALLOCATE(Done(SIZE(PS)), CM % RowOwner(n)); Cm % RowOwner=-1


    Parallel = CurrentModel % Solver % Parallel
    IF( Parallel ) CALL SetCircuitsParallelInfo()

    ! COUNT SIZES:
    ! ============
    dofsdone = .FALSE.

    CALL CountBasicCircuitEquations(Rows, Cnts)
    CALL CountComponentEquations(Rows, Cnts, Done, dofsdone)

    ! ALLOCATE CRS STRUCTURES (if need be):
    ! =====================================

    n = SUM(Cnts)

    IF (n<=0) THEN
      CM % NumberOfRows = 0
      CALL CircuitsRecordBuild()
      DEALLOCATE(Rows,Cnts,Done)
      ! FreeMatrix rather than a bare DEALLOCATE of CM: RHS, RowOwner and, in
      ! parallel, ParallelInfo % NeighbourList were all allocated above and were
      ! being leaked with it.
      CALL FreeMatrix(CM); CM=>Null()
      Asolver %  Matrix % AddMatrix => CM
      CurrentModel % CircuitModel % CircuitMatrix=>CM
      RETURN
    END IF

    ALLOCATE(Cols(n+1), Values(n+1))
    Cols = 0; Values = 0._dp

    ! CREATE ROW POINTERS:
    ! ====================

    CM % NumberOfRows = nm + Circuit_tot_n
    Rows(1) = 1
    DO i=2,CM % NumberOfRows+1
      Rows(i) = Rows(i-1) + Cnts(i-1)
    END DO

    Cnts = 0

    ! CREATE COLUMNS:
    ! ===============

    CALL CreateBasicCircuitEquations(Rows, Cols, Cnts)
    CALL CreateComponentEquations(Rows, Cols, Cnts, Done, dofsdone)

    IF (n /= SUM(Cnts)) THEN
      CALL Fatal('Circuits_MatrixInit', &
                 'Inconsistent number of matrix elements: '//I2S(n)//' vs. '//I2S(SUM(CNTs)))
    END IF

    DEALLOCATE( Cnts, Done )
    CM % Rows => Rows
    CM % Cols => Cols
    CM % Values => Values
    CALL CRS_SortMatrix(CM)

    Asolver %  Matrix % AddMatrix => CM

    CALL CircuitsRecordBuild()
!------------------------------------------------------------------------------
  END SUBROUTINE Circuits_MatrixInit
!------------------------------------------------------------------------------


END MODULE CircMatInitMod


