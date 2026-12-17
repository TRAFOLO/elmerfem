!/*****************************************************************************/
! *
! *  Elmer, A Finite Element Software for Multiphysical Problems
! *
! *  Copyright 1st April 1995 - , CSC - IT Center for Science Ltd., Finland
! *
! *  This library is free software; you can redistribute it and/or
! *  modify it under the terms of the GNU Lesser General Public
! *  License as published by the Free Software Foundation; either
! *  version 2.1 of the License, or (at your option) any later version.
! *
! *  This library is distributed in the hope that it will be useful,
! *  but WITHOUT ANY WARRANTY; without even the implied warranty of
! *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
! *  Lesser General Public License for more details.
! *
! *  You should have received a copy of the GNU Lesser General Public
! *  License along with this library (in file ../LGPL-2.1); if not, write
! *  to the Free Software Foundation, Inc., 51 Franklin Street,
! *  Fifth Floor, Boston, MA  02110-1301  USA
! *
! *****************************************************************************/
!/******************************************************************************
! *
! *  Authors: Peter Råback, Juha Ruokolainen
! *  Email:   Peter.Raback@csc.fi
! *  Web:     http://www.csc.fi/elmer
! *  Address: CSC - IT Center for Science Ltd.
! *           Keilaranta 14
! *           02101 Espoo, Finland
! *
! *  Original Date: 5.9.2013
! *
! *****************************************************************************/


!------------------------------------------------------------------------------
!> The coil types CoilSolver gives the conductivity fix when the SIF does not say.
!------------------------------------------------------------------------------
MODULE CoilSolverUtils

  IMPLICIT NONE

CONTAINS

  !> The turns of a litz or foil coil are in series and carry the same current, so its
  !> current density is even, as the fix makes it. A solid conductor carries its current
  !> by its own conductivity.
  FUNCTION CoilHasEvenCurrent( CoilType ) RESULT( Even )
    CHARACTER(*), INTENT(IN) :: CoilType
    LOGICAL :: Even

    SELECT CASE( CoilType )
    CASE( 'stranded','foil winding','foil sheet','flat wire' )
      Even = .TRUE.
    CASE DEFAULT
      Even = .FALSE.
    END SELECT
  END FUNCTION CoilHasEvenCurrent

END MODULE CoilSolverUtils


!------------------------------------------------------------------------------
!> Subroutine that helps to give current sources for closed coils. Normally there
!> is the difficulty that the potential in such a coil should be discontinuous.
!> In this solver two different potential fields are solved (say a left and a right
!> field). The two fields have different boundary conditions that are automatically
!> set on the bulk nodes so that a current is induced. The solution settles typically
!> on the other side such that the union of the solutions is always reasonable.
!> The main assumption is that the coil axis is aligned with the z-axis.
!
!> The module includes a special user function that returns the potential
!> at the good side.
!
!> \ingroup Solvers
!------------------------------------------------------------------------------


SUBROUTINE CoilSolver_init( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  USE CoilSolverUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(ValueList_t), POINTER :: Params, BC
  INTEGER :: dim, i
  LOGICAL :: Found, CalcCurr, CalculateElemental, CalculateNodal, FixConductivity
  INTEGER, POINTER :: ElBCs(:)

  dim = CoordinateSystemDimension()
  Params => GetSolverParams()

  CalculateElemental = ListGetLogical( Params,'Calculate Elemental Fields',Found )
  CalculateNodal = ListGetLogical( Params,'Calculate Nodal Fields',Found )
  IF(.NOT. Found ) CalculateNodal = .TRUE.

  CALL ListAddNewString( Params,'Variable','-nooutput CoilTmp')

  CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
      'CoilPot')

  ! Why: the right setting follows from the coil types, so a SIF need not state it
  ! (DEV-1747). Before: without the key the fix was off for every coil, and litz and foil
  ! needed "Coil Conductivity Fix = True". Now they get the fix without the key, and other
  ! coils do not; a given key acts as before. Limits: only a coil with a Component that
  ! states its "Coil Type" gets the fix this way.
  FixConductivity = GetLogical( Params,'Coil Conductivity Fix', Found )
  IF( .NOT. Found ) THEN
    DO i=1,Model % NumberOfComponents
      IF( CoilHasEvenCurrent( ListGetString( Model % Components(i) % Values,'Coil Type',Found ) ) ) &
          FixConductivity = .TRUE.
    END DO
    IF( FixConductivity ) CALL ListAddLogical( Params,'Coil Conductivity Fix By Type',.TRUE. )
  END IF

  IF( FixConductivity ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
        'CoilFix')
  END IF

  IF( GetLogical( Params,'Coil Closed', Found ) .OR. &
      ListGetLogicalAnyComponent( Model,'Coil Closed') ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
        'CoilPotB')
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
        'PotSelect')

    IF( GetLogical( Params,'Save Coil Set', Found ) ) THEN
      CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
          'CoilSetB')
    END IF
  END IF

  IF( GetLogical( Params,'Save Coil Set', Found ) ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
        'CoilSet')
  END IF

  IF( GetLogical( Params,'Save Coil Index', Found ) ) THEN
    CALL ListAddString( Params,NextFreeKeyword('Exported Variable',Params),&
        '-elem CoilIndex e')
  END IF

  IF(.NOT. CalculateElemental ) THEN
    IF( ListGetLogical( Params,'Fix Input Current Density',Found ) ) THEN
      CalculateElemental = .TRUE.
      CALL Info('CoilSolver_int','Computing elemental field as only that can be fixed!')
    END IF
  END IF

  IF( CalculateElemental ) THEN
    CALL ListAddString( Params,&
        NextFreeKeyword('Exported Variable',Params),&
        '-dg -dofs '//I2S(dim)//' CoilCurrent e')
  END IF
  IF( CalculateNodal ) THEN
    CALL ListAddString( Params,&
        NextFreeKeyword('Exported Variable',Params),&
        '-dofs '//I2S(dim)//' CoilCurrent')
  END IF

! Loads are needed to compute the induced currents in a numerically optimal way
  CALL ListAddLogical( Params,'Calculate Loads',.TRUE.)

  DO i=1,Model % NumberOfComponents
    Params => Model % Components(i) % Values

    ElBCs => ListGetIntegerArray(Params, 'Electrode Boundaries', Found)
    IF(.NOT. Found) CYCLE

    IF(SIZE(ElBCs) /= 2) THEN
      CALL Warn('CoilSolver_init','For CoilSolver the size of "Electrode Boundaries must be two!')
      CYCLE
    END IF

    BC => CurrentModel % BCs(ElBCs(1)) % Values
    IF (.NOT. ASSOCIATED(BC) ) CALL Fatal('CoilSolver_init', 'Boundary not found!')
    IF( ListGetLogical( BC,'Coil Start', Found ) ) THEN
      CALL Fatal('CoilSolver_init',&
          '"Electrode Boundaries(1)" not consistent with given "Coil Start" in bc '//I2S(ElBCs(1)))
    END IF
    CALL ListAddLogical( BC,'Coil End',.TRUE.)

    BC => CurrentModel % BCs(ElBCs(2)) % Values
    IF (.NOT. ASSOCIATED(BC) ) CALL Fatal('CoilSolver_init', 'Boundary not found!')
    IF( ListGetLogical( BC,'Coil End', Found ) ) THEN
      CALL Fatal('CoilSolver_init',&
          '"Electrode Boundaries(2)" not consistent with given "Coil End" in bc '//I2S(ElBCs(2)))
    END IF
    CALL ListAddNewLogical( BC,'Coil Start',.TRUE.)

    CALL Info('CoilSolver_init','"Coil Start" and "Coil End" set to "Electrode Boundaries"',Level=5)

  END DO


END SUBROUTINE CoilSolver_init



!------------------------------------------------------------------------------
SUBROUTINE CoilSolver( Model,Solver,dt,TransientSimulation )
!------------------------------------------------------------------------------
  USE DefUtils
  USE CoilSolverUtils

  IMPLICIT NONE
!------------------------------------------------------------------------------
  TYPE(Solver_t) :: Solver
  TYPE(Model_t) :: Model
  REAL(KIND=dp) :: dt
  LOGICAL :: TransientSimulation
!------------------------------------------------------------------------------
! Local variables
!------------------------------------------------------------------------------
  TYPE(Element_t),POINTER :: Element
  REAL(KIND=dp) :: Norm, s
  INTEGER :: i,j,k,n, nb, nd, t, active, iter, Part, sgn, nsize, CoilParts, &
       MaxNonlinIter, dim,dimi,ierr, NoCoils, MaxNoCoils
  INTEGER, POINTER :: Perm(:), Set(:),TargetBodies(:)
  INTEGER, ALLOCATABLE, TARGET :: SetA(:), SetB(:)
  TYPE(Matrix_t), POINTER :: StiffMatrix
  REAL(KIND=dp), POINTER :: ForceVector(:)
  TYPE(Variable_t), POINTER :: PotVar, FixVar, SolVar, FluxVar, FluxVarE, LoadVar, DistVar
  TYPE(Variable_t), POINTER :: PotVarA,PotVarB,PotSelect,CoilIndexVar,CoilSetVar
  TYPE(Mesh_t), POINTER :: Mesh
  TYPE(ValueList_t), POINTER :: Params, CoilList, BC
  REAL(KIND=dp) :: CoilCrossSection,InitialCurrent, Coeff, val, x0
  REAL(KIND=dp), ALLOCATABLE :: DesiredCoilCurrent(:), DesiredCurrentDensity(:),&
      CoilHelicity(:),CoilNormals(:,:)
  LOGICAL :: Found, CoilClosed, CoilAnisotropic, UseDistance, FixConductivity, &
      FitCoil, SelectNodes, CalcCurr, UseUnityCond, ThisIsCoil, FixByType
  LOGICAL, ALLOCATABLE :: GotCurr(:), GotDens(:), NormalizeCoil(:), CoilBodies(:)
  ! What the conductivity fix acts on, by coil and by body, and the dofs it leaves alone.
  LOGICAL, ALLOCATABLE :: FixCoil(:), FixBody(:), KeepDof(:)
  REAL(KIND=dp) :: FixGrad
  REAL(KIND=dp) :: CoilCenter(3), CoilNormal(3), CoilTangent1(3), CoilTangent2(3), &
      MinCurr(3),MaxCurr(3),TmpCurr(3)
  REAL(KIND=dp) :: CutDirA(3), CutNormalA(3), CutDirB(3), CutNormalB(3), SelectDir(3)
  INTEGER :: KeepPieceA, KeepPieceB
  LOGICAL :: TangentGiven
  INTEGER, ALLOCATABLE :: CoilIndex(:)
  INTEGER, ALLOCATABLE :: CoilCompInd(:)
  CHARACTER(LEN=MAX_NAME_LEN) :: CondName, EqName, CoilType
  LOGICAL :: OneCut, TestCut
  CHARACTER(*), PARAMETER :: Caller = 'CoilSolver'


 !------------------------------------------------------------------------------

  IF(.NOT. ASSOCIATED(Solver % Matrix) ) RETURN

  CALL Info(Caller,'--------------------------------------')
  CALL Info(Caller,'Solving current distribution in a coil')
  CALL Info(Caller,'--------------------------------------')

  Params => GetSolverParams()

  nsize = SIZE( Solver % Variable % Values )
  StiffMatrix => Solver % Matrix
  ForceVector => Solver % Matrix % Rhs
  Mesh => Solver % Mesh
  SolVar => Solver % Variable
  Perm => SolVar % Perm

  dim = CoordinateSystemDimension()

  ! The following definiotions are same for all coils, even IF there would be many
  !--------------------------------------------------------------------------------
  FixConductivity = GetLogical( Params,'Coil Conductivity Fix', Found )
  ! CoilSolver_init sets this one when the SIF does not give the key above.
  FixByType = GetLogical( Params,'Coil Conductivity Fix By Type', Found )
  IF( FixByType ) FixConductivity = .TRUE.

  CoilAnisotropic = GetLogical( Params,'Coil Anisotropic', Found )

  CondName = GetString( Params,'Electric Conductivity Name',Found )
  IF( .NOT. Found ) CondName = 'Electric Conductivity'

  UseUnityCond = GetLogical( Params,'Use Unity Conductivity',Found )

  UseDistance = GetLogical( Params,'Use Wall Distance',Found)
  IF( UseDistance ) THEN
     DistVar => VariableGet( Mesh % Variables,'Wall Distance' )
     IF( .NOT. ASSOCIATED( DistVar ) ) THEN
        CALL Fatal(Caller,'> Wall Distance < not associated!')
     END IF
  END IF


  CoilClosed = GetLogical( Params,'Coil Closed', Found ) .OR. &
      ListGetLogicalAnyComponent( Model,'Coil Closed')

  IF( CoilClosed ) THEN
    CALL Info(Caller,'Assuming that all coils are closed!',Level=5)
    CoilParts = 2
  ELSE
    CALL Info(Caller,'Assuming that all coils are open!',Level=5)
    IF( .NOT. ListGetLogicalAnyBC( Model,'Coil Start') ) THEN
      CALL Fatal(Caller,'> Coil Start < must be defined on some BC')
    END IF
    IF( .NOT. ListGetLogicalAnyBC( Model,'Coil End') ) THEN
      CALL Fatal(Caller,'> Coil End < must be defined on some BC')
    END IF
    CoilParts = 1
  END IF

  CalcCurr = GetLogical( Params,'Calculate Coil Current',Found )
  IF( .NOT. Found ) CalcCurr = .TRUE.

  IF( FixConductivity ) THEN
    IF( CoilAnisotropic ) THEN
      MaxNonlinIter = 3
    ELSE
      MaxNonlinIter = 2
    END IF
  ELSE
    MaxNonlinIter = 1
  END IF

  PotVarA => VariableGet( Mesh % Variables,'CoilPot' )
  ALLOCATE( SetA(nsize) )
  SetA = 0

  IF( .NOT. ASSOCIATED( PotVarA ) ) THEN
    CALL Fatal(Caller,'CoilPot not associated!')
  END IF

  ALLOCATE(CoilBodies(Model % NumberOfBodies), FixBody(Model % NumberOfBodies))
  CoilBodies = .FALSE.
  FixBody = .FALSE.

  TestCut = .FALSE.
  OneCut = .FALSE.
  IF( CoilParts == 2 ) THEN
    OneCut = GetLogical( Params,'Single Coil Cut',Found ) .OR. &
        ListGetLogicalAnyComponent( Model,'Single Coil Cut')
    TestCut = GetLogical( Params,'Test Coil Cut',Found )

    ALLOCATE( SetB(nsize) )
    SetB = 0

    PotVarB => VariableGet( Mesh % Variables,'CoilPotB' )
    IF( .NOT. ASSOCIATED( PotVarB ) ) THEN
      CALL Fatal(Caller,'CoilPotB not associated!')
    END IF
    PotSelect => VariableGet( Mesh % Variables,'PotSelect' )
    IF( .NOT. ASSOCIATED( PotSelect ) ) THEN
      CALL Fatal(Caller,'PotSelect not associated!')
    END IF
  END IF

  IF( FixConductivity ) THEN
    FixVar => VariableGet( Mesh % Variables,'CoilFix' )
    IF( .NOT. ASSOCIATED( FixVar ) ) THEN
      CALL Fatal(Caller,'CoilFix not associated!')
    END IF
    FixVar % Values = 1.0_dp
  END IF

  ! Get the loads
  LoadVar => VariableGet( Mesh % Variables, TRIM(SolVar % Name)//' Loads' )
  IF( .NOT. ASSOCIATED( LoadVar ) ) THEN
    CALL Fatal(Caller,'> '//TRIM(SolVar % Name)//' < Loads not associated!')
  END IF

  ! Some optional postprocessing mainly for debugging purposes
  CoilIndexVar => VariableGet( Mesh % Variables,'CoilIndex e' )
  IF( ASSOCIATED( CoilIndexVar ) ) THEN
    CALL Info(Caller,'Saving elemental coil index to variable >CoilIndex e<')
  END IF


  MaxNoCoils = MAX( 1, Model % NumberOfComponents )
  ALLOCATE( DesiredCoilCurrent( MaxNoCoils ), DesiredCurrentDensity(MaxNoCoils), &
      GotCurr( MaxNoCoils ), GotDens( MaxNoCoils), NormalizeCoil(MaxNoCoils), &
      CoilHelicity(MaxNoCoils),CoilNormals(MaxNoCoils,3),CoilCompInd(MaxNoCoils), &
      FixCoil(MaxNoCoils))
  FixCoil = .FALSE.
  ! 0 marks a coil defined by the Solver section rather than by a Component.
  CoilCompInd = 0
  DesiredCoilCurrent = 0.0_dp
  GotCurr = .FALSE.
  GotDens = .FALSE.
  NormalizeCoil = .FALSE.
  CoilHelicity = 0.0_dp
  CoilNormals = 0.0_dp

  ALLOCATE( CoilIndex(SIZE(LoadVar % Perm)))
  CoilIndex = 0

  ! These are different for different coils, would there be many
  !-----------------------------------------------------------------------
  NoCoils = 0
  SelectNodes = .FALSE.
  DO i=1,Model % NumberOfComponents + 1
    IF( i <= Model % NumberOfComponents ) THEN
      CoilList => Model % Components(i) % Values

      ! Currently we assume that we have an active coil if any keyword starting with
      ! "coil" is found. This used to be more stringent criteria requiring "coil type".
      ThisIsCoil = ListCheckPrefix( CoilList,'Coil' )
      IF(.NOT. ThisIsCoil) CYCLE

      TargetBodies => ListGetIntegerArray( CoilList,'Master Bodies',Found )
      IF( .NOT. Found ) TargetBodies => ListGetIntegerArray( CoilList,'Body',Found )
      IF( .NOT. Found ) THEN
        ! Why: a coil on boundaries only ("Master BCs"), such as a massive coil with
        ! the impedance boundary, has no bulk for this solver to fit; the circuit and
        ! field solvers handle it. Before: it stopped here, so it could not share a
        ! model with a closed coil, which runs this solver. Limits: such a coil gets
        ! no CoilSolver current; a coil with neither bodies nor boundaries still stops.
        IF( ListCheckPresent( CoilList,'Master BCs' ) ) THEN
          CALL Info(Caller,'Skipping coil on boundaries in Component: '//I2S(i),Level=7)
          CYCLE
        END IF
        CALL Fatal(Caller,'Coil fitting requires > Master Bodies <')
      END IF

      CALL Info(Caller,'Treating coil in Component: '//I2S(i),Level=7)
      CoilBodies(TargetBodies) = .TRUE.

      IF(i==1) THEN
        IF( ListCheckPresent( Params,'Coil Normal') ) &
            CALL Fatal(Caller,'Place "Coil Normal" also in component section')
        IF( ListCheckPresent( Params,'Coil Center') ) &
            CALL Fatal(Caller,'Place "Coil Center" also in component section')
      END IF

      NoCoils = NoCoils + 1
      CALL MarkCoilNodes(TargetBodies, NoCoils, Found )
      IF(.NOT. Found) THEN
        ! Ok, we didn't find any active nodes. Do not continue with this coil.
        NoCoils = NoCoils - 1
        CYCLE
      END IF
      CoilCompInd(NoCoils) = i

      ! Why: the conductivity fix evens the current density out, as in foil and litz,
      ! while a solid conductor carries its current by its own conductivity; in a closed
      ! solid coil it biased the circulation the circuit measures (DEV-1747). Before: the
      ! fix ran on every coil, so a model with such a coil had to switch it off for all
      ! its coils. Limits: if the SIF gives the key, only a closed coil with "Single Coil
      ! Cut" and "Coil Type = massive" is left out.
      CoilType = ListGetString( CoilList,'Coil Type',Found )
      IF( FixByType ) THEN
        FixCoil(NoCoils) = CoilHasEvenCurrent( CoilType )
      ELSE
        FixCoil(NoCoils) = FixConductivity .AND. .NOT. ( OneCut .AND. CoilType == 'massive' )
      END IF

      IF( CoilClosed ) THEN
        SelectNodes = .TRUE.
        CALL DefineCoilCenter( CoilCenter, CoilList, TargetBodies )
        CALL DefineCoilParameters( CoilNormal, CoilTangent1, CoilTangent2, &
            TangentGiven, CoilList, TargetBodies )
      END IF
    ELSE
      IF( NoCoils > 0 ) THEN
        ! Check that we do not try to solve the coil equations in places where the coil is not defined!
        ! This can happen if we give components, not when the Solver section defines the coil.
        Active = GetNOFActive()
        DO t=1,Active
          Element => GetActiveElement(t)
          j = Element % BodyId
          IF(.NOT. CoilBodies(j)) THEN
            CALL Fatal(Caller,'CoilSolver body '//I2S(j)//' active in Equation but not in Component!')
          END IF
        END DO
        DEALLOCATE(CoilBodies)
        EXIT
      END IF

      NoCoils = 1
      CoilList => Params
      ! The coil of the Solver section has no "Coil Type", so only the key gives it the fix.
      FixCoil(NoCoils) = FixConductivity .AND. .NOT. FixByType
      IF( CoilClosed ) THEN
        CALL DefineCoilCenter( CoilCenter, Params )
        CALL DefineCoilParameters( CoilNormal, CoilTangent1, CoilTangent2, &
            TangentGiven, Params )
      END IF
      CoilNormals(NoCoils,:) = CoilNormal
    END IF

    ! Choose nodes where the Dirichlet values are set.
    IF( CoilClosed ) THEN
      CALL ChooseCleanCut( TangentGiven .OR. ListCheckPresent( Params,'Coil Tangent') )

      Set => SetA
      CALL ChooseFixedBulkNodesNarrow(Set,1,SelectNodes,CutDirA,CutNormalA)
      IF( OneCut ) CALL ChooseCoilCut(Set,SelectNodes,KeepPieceA)

      Set => SetB
      CALL ChooseFixedBulkNodesNarrow(Set,2,SelectNodes,CutDirB,CutNormalB)
      IF( OneCut ) CALL ChooseCoilCut(Set,SelectNodes,KeepPieceB)

      ! The circuit side reads this back to know that the cut potential it
      ! normalizes ramps once over the whole wire instead of once per turn.
      IF( OneCut .AND. CoilCompInd(NoCoils) > 0 ) THEN
        CALL ListAddLogical( Model % Components(CoilCompInd(NoCoils)) % Values, &
            'Single Coil Cut', .TRUE. )
      END IF
    ELSE
      Set => SetA
      CALL ChooseFixedEndNodes(Set)
    END IF

    DesiredCoilCurrent(NoCoils) = ListGetCReal( CoilList,'Desired Coil Current',Found )
    IF(.NOT. Found ) DesiredCoilCurrent(NoCoils) = 1.0_dp
    GotCurr(NoCoils) = Found

    DesiredCurrentDensity(NoCoils) = ListGetCReal( CoilList,'Desired Current Density',Found)
    IF(.NOT. Found ) DesiredCurrentDensity(NoCoils) = 1.0_dp
    GotDens(NoCoils) = Found

    NormalizeCoil(NoCoils) = ListGetLogical( CoilList,'Normalize Coil Current',Found )
    IF(.NOT. Found ) THEN
      IF( ListGetLogical( Params,'Normalize Coil Current',Found ) ) NormalizeCoil(NoCoils) = .TRUE.
    END IF

    ! If we know the coil cross section we can relate the wishes in total
    ! current through cross section and current density.
    CoilCrossSection = ListGetCReal( CoilList,'Coil Cross Section',Found )
    IF( Found ) THEN
      IF( GotCurr(NoCoils) ) THEN
        DesiredCurrentDensity(NoCoils) = DesiredCoilCurrent(NoCoils) / CoilCrossSection
        GotDens(NoCoils) = .TRUE.
      ELSE IF( GotDens(NoCoils) ) THEN
        DesiredCoilCurrent(NoCoils) = DesiredCurrentDensity(NoCoils) * CoilCrossSection
        GotCurr(NoCoils) = .TRUE.
      END IF
    END IF

    CoilHelicity(NoCoils) = ListGetCReal( CoilList,'Coil Helicity',Found )

    IF( CoilCompInd(NoCoils) > 0 ) THEN
      FixBody(TargetBodies) = FixCoil(NoCoils)
      IF( FixConductivity .AND. .NOT. FixCoil(NoCoils) ) CALL Info(Caller,&
          'No conductivity fix for the coil in Component: '//I2S(i),Level=5)
    ELSE
      FixBody = FixCoil(NoCoils)
    END IF
  END DO

  CALL Info(Caller,'Coil system consists of '//I2S(NoCoils)//' coils',Level=7)

  FixConductivity = ANY( FixCoil )
  IF( .NOT. FixConductivity ) MaxNonlinIter = 1

  ! A coil left out of the fix keeps the result of the first pass to the last digit, also
  ! the scale of "CoilPot", which a SIF may use as the voltage of the coil. A node that
  ! coils share belongs to the last of them, as in ScalePotential.
  ALLOCATE( KeepDof(SIZE(PotVarA % Values)) )
  KeepDof = .FALSE.
  DO i=1,SIZE(CoilIndex)
    IF( CoilIndex(i) == 0 ) CYCLE
    j = PotVarA % Perm(i)
    IF( j > 0 ) KeepDof(j) = .NOT. FixCoil(CoilIndex(i))
  END DO

  ! Count the fixing nodes just for information
  Set => SetA
  CALL CountFixingNodes(Set,1)
  IF( CoilClosed ) THEN
    CALL Info(Caller,'Defining 2nd set of fixing nodes',Level=20)
    Set => SetB
    CALL CountFixingNodes(Set,2)
  END IF

  IF(TestCut) GOTO 100


  DO iter=1,MaxNonlinIter

    IF( iter > 1 ) THEN
      CALL Info(Caller,'Fixing the conductivity field')

      CALL DefaultInitialize()

      Active = GetNOFActive()
      DO t=1,Active
        Element => GetActiveElement(t)
        n  = GetElementNOFNodes()
        nd = GetElementNOFDOFs()
        CALL LocalFixMatrix(  Element, n, nd )
      END DO

      ! Solve the fixing field
      !--------------------------
      CALL ListAddLogical( Params,'Skip Compute Nonlinear Change',.TRUE.)
      Norm = DefaultSolve()
      FixVar % Values = SolVar % Values
    END IF


    CALL Info(Caller,'Computing the dummy potential field')

    ! ScalePotential sets this from the coils the fix acts on, for the next pass.
    FixGrad = 0.0_dp

    ! For closed coils the solution is computed in two parts
    DO Part = 1,CoilParts

      ! For closed coils the solution is computed in two parts
      IF( Part == 1 ) THEN
        Set => SetA
        PotVar => PotVarA
      ELSE
        Set => SetB
        PotVar => PotVarB
      END IF

      CALL DefaultInitialize()

      Active = GetNOFActive()
      DO t=1,Active
        Element => GetActiveElement(t)
        n  = GetElementNOFNodes()
        nd = GetElementNOFDOFs()
        CALL LocalPotMatrix(  Element, n, nd )
      END DO

      ! This routine is needed to save the BulkValues
      ! Bulk values are needed to compute the currents
      CALL DefaultFinishBulkAssembly()
      CALL DefaultFinishAssembly()

      ! Set the potential values on the nodes
      ! Values 0/1 are used as the potential is later scaled.
      DO i = 1,nsize
        sgn = Set(i)
        IF( sgn == 0 ) CYCLE

        IF( sgn > 0 ) THEN
          val = 1.0_dp
        ELSE
          val = 0.0_dp
        END IF

        CALL UpdateDirichletDof( Solver % Matrix, i, val )
      END DO

      ! If we use narrow strategy we need to cut the connections in the bulk values
      ! between the two different Dirichlet conditions. Otherwise the load computation
      ! will produce crap.
      CALL CutInterfaceConnections( StiffMatrix, Set )

      CALL DefaultDirichletBCs()

      ! Solve the potential field
      !--------------------------
      CALL ListAddLogical( Params,'Skip Compute Nonlinear Change',.FALSE.)

      ! Here solve actually the potential
      !--------------------------------------
      Norm = DefaultSolve()

      IF( iter == 1 ) THEN
        PotVar % Values = SolVar % Values
      ELSE
        WHERE( .NOT. KeepDof ) PotVar % Values = SolVar % Values
      END IF

      CALL ScalePotential()

    END DO
  END DO

  IF( FixConductivity ) THEN
    WHERE( KeepDof ) FixVar % Values = 1.0_dp
  END IF


  ! Compute the current
  !---------------------------------
  IF( CalcCurr ) THEN
    CALL Info(Caller,'Computing current densities',Level=20)
    CALL ListAddLogical( Params,'Calculate Loads',.FALSE.)

    MinCurr = 0.0_dp
    MaxCurr = 0.0_dp

    DO Part = 1,CoilParts

      ! The solution is computed separately for each component
      !--------------------------------------------------------

      DO dimi = 1,dim
        CALL Info(Caller,'Computing current component: '//I2S(dimi),Level=6)

        ! If the coil is computed in two parts then
        ! for the other part pick only the values which are on the better half
        FluxVar => VariableGet( Mesh % Variables,'CoilCurrent '//I2S(dimi) )
        FluxVarE => VariableGet( Mesh % Variables,'CoilCurrent e '//I2S(dimi) )

        IF( .NOT. ( ASSOCIATED( FluxVarE ) .OR. ASSOCIATED( FluxVar ) ) ) THEN
          CALL Fatal(Caller,'CoilCurrent not associated!')
        END IF

        CALL DefaultInitialize()
        Active = GetNOFActive()
        DO t=1,Active
          Element => GetActiveElement(t)
          n  = GetElementNOFNodes()
          nd = GetElementNOFDOFs()
          CALL LocalFluxMatrix(  Element, n, nd, dimi )
        END DO

        IF(ASSOCIATED( FluxVar ) ) THEN
          ! Solve the flux in direction dimi
          !--------------------------------------
          CALL ListAddLogical( Params,'Skip Compute Nonlinear Change',.TRUE.)
          Norm = DefaultSolve()

          MinCurr(dimi) = MINVAL( SolVar % Values )
          MaxCurr(dimi) = MAXVAL( SolVar % Values )

          FluxVar % Values = SolVar % Values
        ELSE
          MinCurr(dimi) = MINVAL( FluxVarE % Values(dimi::dim) )
          MaxCurr(dimi) = MAXVAL( FluxVarE % Values(dimi::dim) )
        END IF
      END DO

      IF( ParEnv % PEs > 1 ) THEN
        TmpCurr = MinCurr
        CALL MPI_ALLREDUCE(MinCurr,TmpCurr,3,MPI_DOUBLE_PRECISION,MPI_MIN,ParEnv % ActiveComm,ierr)
        MinCurr = TmpCurr
        TmpCurr = MaxCurr
        CALL MPI_ALLREDUCE(MaxCurr,TmpCurr,3,MPI_DOUBLE_PRECISION,MPI_MAX,ParEnv % ActiveComm,ierr)
        MaxCurr = TmpCurr
      END IF

      WRITE( Message,'(A,3ES12.4)') 'Minimum current components: ',MinCurr
      CALL Info(Caller,Message,Level=7)
      WRITE( Message,'(A,3ES12.4)') 'Maximum current components: ',MaxCurr
      CALL Info(Caller,Message,Level=7)
    END DO

    CALL NormalizeCurrentDensity()

    CALL ListAddLogical( Params,'Calculate Loads',.TRUE.)
  END IF

  IF( ListGetLogical( Params,'Fix Input Current Density',Found ) ) THEN
    CALL Info(Caller,'Finding fixing potential for elemental current density!')

    FluxVarE => VariableGet( Mesh % Variables,'CoilCurrent E')
    IF( .NOT. ( ASSOCIATED( FluxVarE ) ) ) THEN
      CALL Fatal(Caller,'Fixing can be done only for elemental coil current!')
    END IF

    CALL DefaultInitialize()
    Active = GetNOFActive()
    DO t=1,Active
      Element => GetActiveElement(t)
      n  = GetElementNOFNodes()
      nd = GetElementNOFDOFs()
      CALL LocalCorrMatrix(  Element, n, nd )
    END DO

    ! Only Default dirichlet conditions activate the BCs above!
    IF( .NOT. CoilClosed ) THEN
      DO i=1,Model % NumberOfBCs
        BC => Model % BCs(i) % Values
        IF( ListGetLogical( BC,'Coil Start', Found ) .OR. ListGetLogical( BC,'Coil End', Found ) ) THEN
          CALL ListAddConstReal( BC,Solver % Variable % Name, 0.0_dp )
        END IF
      END DO
    ELSE
      i = ParEnv % MyPe
      i = ParallelReduction(i,1)
      IF(i==ParEnv % MyPe) THEN
        ! Set just one Dirichlet node.
        ! This is always set in the 1st partition.
        CALL UpdateDirichletDof(Solver % Matrix, 1, 0._dp)
      END IF
    END IF

    ! Only Default dirichlet conditions activate the BCs above!
    CALL DefaultDirichletBCs()

    Solver % Variable % Values = 0
    Norm = DefaultSolve()

    IF( .NOT. CoilClosed ) THEN
      DO i=1,Model % NumberOfBCs
        BC => Model % BCs(i) % Values
        IF( ListGetLogical( BC,'Coil Start', Found ) .OR. ListGetLogical( BC,'Coil End', Found ) ) THEN
          CALL ListRemove( BC,Solver % Variable % Name )
        END IF
      END DO
    END IF

    CALL Info(Caller,'Fixing elemental current density to be divergence free!')
    DO t=1,Active
      Element => GetActiveElement(t)
      n  = GetElementNOFNodes()
      nd = GetElementNOFDOFs()
      CALL LocalCorrCurrent(  Element, n, nd )
    END DO
  END IF

100 CONTINUE


  ! Some optional postprocessing mainly for debugging purposes
  CoilSetVar => VariableGet( Mesh % Variables,'CoilSet' )
  IF( ASSOCIATED( CoilSetVar ) ) THEN
    DO i=1,Mesh % NumberOfNodes
      j = CoilSetVar % Perm(i)
      IF( j > 0 ) CoilSetVar % Values(j) = 1.0_dp * SetA(j)
    END DO
  END IF

  IF( CoilParts == 2 ) THEN
    CoilSetVar => VariableGet( Mesh % Variables,'CoilSetB' )
    IF( ASSOCIATED( CoilSetVar ) ) THEN
      DO i=1,Mesh % NumberOfNodes
        j = CoilSetVar % Perm(i)
        IF( j > 0 ) CoilSetVar % Values(j) = 1.0_dp * SetB(j)
      END DO
    END IF
  END IF

  ! Finally, always use the primary variable for testing convergence in
  ! coupled system level etc.
  Solver % Variable % Values = PotVarA % Values

  IF( InfoActive(30) ) THEN
    CALL Info(Caller,'Final current densities')
    IF( ASSOCIATED( FLuxVar ) ) THEN
      CALL VectorValuesRange(FluxVar % Values,SIZE(FluxVar % Values),'Current density')
    END IF
    IF( ASSOCIATED( FLuxVare ) ) THEN
      CALL VectorValuesRange(FluxVare % Values,SIZE(FluxVare % Values),'Current density e')
    END IF
  END IF


  CALL Info(Caller,'All done',Level=7)
  CALL Info(Caller,'--------------------------------------')



CONTAINS


!------------------------------------------------------------------------------
  SUBROUTINE CutInterfaceConnections( A, Set )
!------------------------------------------------------------------------------
    TYPE(Matrix_t) :: A
    INTEGER, POINTER :: Set(:)
!------------------------------------------------------------------------------
    INTEGER, POINTER  CONTIG :: Cols(:),Rows(:)
    REAL(KIND=dp), POINTER  CONTIG :: Values(:)

    INTEGER :: i,j,k,n,cnt,s1,s2,dia

!------------------------------------------------------------------------------
     n = A % NumberOfRows
     Rows   => A % Rows
     Cols   => A % Cols

     IF(.NOT. ASSOCIATED( A % BulkValues ) ) THEN
       CALL Fatal('CutInterfaceConnections','Do not have bulk values!')
     END IF
     Values => A % BulkValues

     cnt = 0

     DO i=1,n
       s1 = Set(i)
       IF( s1 == 0 ) CYCLE
       dia = A % Diag(i)
       DO j=Rows(i),Rows(i+1)-1
         k = Cols(j)
         s2 = Set(k)

         ! This product has negative sign only when the dofs are in different side of the
         ! interface.
         IF( s1 * s2 < 0 ) THEN
           ! The diagonal needs also to be compensated for the cut connections.
           ! For Laplace operator the row sum is known to be zero.
           A % BulkValues(dia) = A % BulkValues(dia) + A % BulkValues(j)
           A % BulkValues(j) = 0.0_dp
           cnt = cnt + 1
         END IF
       END DO
     END DO

     cnt = ParallelReduction(cnt)

     CALL Info('CutInterfaceConnections','Number of connections cut: '//I2S(cnt),Level=7)

!------------------------------------------------------------------------------
   END SUBROUTINE CutInterfaceConnections
!------------------------------------------------------------------------------

   ! If there will be many coils then mark no nodes associated to them
   !------------------------------------------------------------------------------
   SUBROUTINE MarkCoilNodes(TargetBodies, Coil, CoilActive )

     INTEGER :: TargetBodies(:)
     INTEGER :: Coil
     LOGICAL :: CoilActive

     INTEGER :: Active, e, n, i, j, k
     TYPE(Element_t), POINTER :: Element

     CoilActive = .TRUE.

     EqName = ListGetString( Params, 'Equation', Found)
     DO i=1,SIZE(TargetBodies)
       j = TargetBodies(i)
       k = ListGetInteger( Model % Bodies(j) % Values, 'Equation', Found )
       IF(.NOT. ListGetLogical(Model % Equations(k) % Values,EqName,Found)) THEN
         CoilActive = .FALSE.
         CALL Warn(Caller,'CoilSolver body '//I2S(j)//' active in Component but not in Equation!')
       END IF
     END DO
     IF(.NOT. CoilActive) RETURN

     Active = GetNOFActive()
     DO e=1,Active
       Element => GetActiveElement(e)
       n  = GetElementNOFNodes()
       IF( ALL( TargetBodies /= Element % BodyId ) ) CYCLE
       CoilIndex( Element % NodeIndexes ) = NoCoils

       IF( ASSOCIATED( CoilIndexVar ) ) THEN
         n = CoilIndexVar % Perm( Element % ElementIndex )
         IF( n > 0 ) CoilIndexVar % Values(n) = 1.0_dp * NoCoils
       END IF
     END DO
   END SUBROUTINE MarkCoilNodes



  ! Chooses bulk nodes which are used to set the artificial boundary conditions
  ! in the middle of the coil.
  !----------------------------------------------------------------------------
  SUBROUTINE DefineCoilCenter(CoilCenter, Params, TargetBodies)
    REAL(KIND=dp) :: CoilCenter(3)
    TYPE(ValueList_t), POINTER :: Params
    INTEGER, OPTIONAL :: TargetBodies(:)

    REAL(KIND=dp), ALLOCATABLE :: Basis(:)
    REAL(KIND=dp) :: DetJ,r(3),s
    INTEGER :: e,t,i,j,n,Active,ierr
    LOGICAL :: stat,Found,CoilCenterSet
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: Volume,Center(3),SerTmp(4),ParTmp(4)
    REAL(KIND=dp), POINTER :: HelperArray(:,:)
    REAL(KIND=dp) :: rArray(3,1)

    n = Mesh % MaxElementNodes
    ALLOCATE( Basis(n) )

    HelperArray => ListGetConstRealArray( Params, 'Coil Center', CoilCenterSet)
    IF( CoilCenterSet ) THEN
      Center(1:3) = HelperArray(1:3,1)
    ELSE
      Center(1) = ListGetCReal( Params,'Coil x0',CoilCenterSet)
      Center(2) = ListGetCReal( Params,'Coil y0',Found)
      CoilCenterSet = CoilCenterSet .OR. Found
      Center(3) = ListGetCReal( Params,'Coil z0',Found)
      CoilCenterSet = CoilCenterSet .OR. Found
    END IF

    IF( CoilCenterSet ) THEN
      CoilCenter = Center
      CALL Info(Caller,'Coil center defined by user',Level=20)
      RETURN
    END IF

    ! If coil center not given by user then compute the center of the coil
    !---------------------------------------------------------------------
    Volume = 0.0_dp
    Active = GetNOFActive()
    DO e=1,Active
      Element => GetActiveElement(e)
      n  = GetElementNOFNodes()

      IF( PRESENT( TargetBodies ) ) THEN
        IF( ALL( TargetBodies /= Element % BodyId ) ) CYCLE
      END IF

      CALL GetElementNodes( Nodes, Element )

      ! Numerical integration:
      !----------------------
      IP = GaussPoints(Element)
      DO t=1,IP % n
        ! Basis function values & derivatives at the integration point:
        !--------------------------------------------------------------
        stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
            IP % W(t), detJ, Basis )

        r(1) = SUM(Nodes % x(1:n)  *Basis(1:n))
        r(2) = SUM(Nodes % y(1:n) * Basis(1:n))
        r(3) = SUM(Nodes % z(1:n) * Basis(1:n))

        s = IP % s(t) * detJ

        Volume = Volume + s
        Center = Center + s * r
      END DO
    END DO


    IF( ParEnv % PEs > 1 ) THEN
      SerTmp(1:3) = Center
      SerTmp(4) = Volume
      CALL MPI_ALLREDUCE(SerTmp,ParTmp,4,MPI_DOUBLE_PRECISION,MPI_SUM,ParEnv % ActiveComm,ierr)
      Center = ParTmp(1:3)
      Volume = ParTmp(4)
    END IF

    IF( Volume < EPSILON( Volume ) ) CALL Fatal('DefineCoilCenter','Coil has no volume!')

    CoilCenter = Center / Volume

    WRITE( Message,'(A,ES12.4)') 'Coil volume:',Volume
    CALL Info(Caller,Message,Level=7)

    WRITE( Message,'(A,3ES12.4)') 'Coil center:',CoilCenter
    CALL Info(Caller,Message,Level=7)

    rArray(1:3,1) = CoilCenter
    CALL ListAddConstRealArray( Params,'Coil Center',3,1,rArray)

  END SUBROUTINE DefineCoilCenter



  ! Chooses bulk nodes which are used to set the artificial boundary conditions
  ! in the middle of the coil.
  !----------------------------------------------------------------------------
  SUBROUTINE DefineCoilParameters(CoilNormal, CoilTangent1, CoilTangent2, &
      TangentGiven, Params, TargetBodies )
    REAL(KIND=dp) :: CoilNormal(3), CoilTangent1(3), CoilTangent2(3)
    LOGICAL :: TangentGiven
    TYPE(ValueList_t), POINTER :: Params
    INTEGER, OPTIONAL :: TargetBodies(:)

    REAL(KIND=dp), POINTER :: HelperArray(:,:)
    REAL(KIND=dp), ALLOCATABLE :: Basis(:)
    REAL(KIND=dp) :: DetJ,r(3),s,CoilTangentTmp(3)
    INTEGER :: e,t,i,j,n,Active,ierr
    LOGICAL :: stat,Found,Found2,TallCoil
    TYPE(Element_t), POINTER :: Element
    TYPE(Nodes_t), SAVE :: Nodes
    TYPE(GaussIntegrationPoints_t) :: IP
    REAL(KIND=dp) :: Imoment(9), EigVec(3,3), EigVal(3), ParTmp(9), CP(3)
    REAL(KIND=dp) :: EigWrk(20)
    INTEGER :: EigInfo, Three
    REAL(KIND=dp) :: rArray(1:3,1)

    TangentGiven = .FALSE.
    FitCoil = GetLogical( Params,'Fit Coil',Found )
    IF(.NOT. Found ) FitCoil = .TRUE.

    HelperArray => ListGetConstRealArray( Params, 'Coil normal', Found)
    IF(.NOT. FitCoil .OR. Found) THEN
      Found2 = .FALSE.
      IF(Found) THEN
        CoilNormal(1:3) = HelperArray(1:3,1)
        HelperArray => ListGetConstRealArray( Params, 'Coil Tangent', Found2)
        TangentGiven = Found2
        IF( Found2 ) THEN
          CoilTangent1(1:3) = HelperArray(1:3,1)
          CoilTangent2 = CrossProduct(CoilNormal,CoilTangent1)
          CoilTangent2 = CoilTangent2 / SQRT(SUM(CoilTangent2**2))
        END IF
      ELSE
        CoilNormal = 0.0_dp
        CoilNormal(3) = 1.0_dp
      END IF
      IF(.NOT.Found2) THEN
        CALL TangentDirections(CoilNormal, CoilTangent1, CoilTangent2)
      END IF
      RETURN
    END IF

    CALL Info('DefineCoilParameters','Fitting the coil by maximizing inertia',Level=7)

    n = Mesh % MaxElementNodes
    ALLOCATE( Basis(n) )

    Imoment = 0.0_dp

    Active = GetNOFActive()

    DO e=1,Active
      Element => GetActiveElement(e)

      IF( PRESENT( TargetBodies ) ) THEN
        IF( ALL( TargetBodies /= Element % BodyId ) ) CYCLE
      END IF

      n  = GetElementNOFNodes()

      CALL GetElementNodes( Nodes, Element )

      ! Numerical integration:
      !----------------------
      IP = GaussPoints(Element)
      DO t=1,IP % n
          ! Basis function values & derivatives at the integration point:
        !--------------------------------------------------------------
        stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
            IP % W(t), detJ, Basis )

        r(1) = SUM(Nodes % x(1:n)  *Basis(1:n))
        r(2) = SUM(Nodes % y(1:n) * Basis(1:n))
        r(3) = SUM(Nodes % z(1:n) * Basis(1:n))

        s = IP % s(t) * detJ
        r = r - CoilCenter

        DO i=1,3
          Imoment(3*(i-1)+i) = Imoment(3*(i-1)+i) + s * SUM( r**2 )
          DO j=1,3
            Imoment(3*(i-1)+j) = Imoment(3*(i-1)+j) - s * r(i) * r(j)
          END DO
        END DO
      END DO
    END DO

    IF( ParEnv % PEs > 1 ) THEN
      CALL MPI_ALLREDUCE(Imoment,ParTmp,9,MPI_DOUBLE_PRECISION,MPI_SUM,ParEnv % ActiveComm,ierr)
      Imoment = ParTmp
    END IF

    ! Normalize the moment equation so that when solving for eigenmodes the DSYEV will be more robust.
    s = SUM(Imoment)
    Imoment = Imoment / s

    s = 1.0_dp
    DO i=1,3
      DO j=1,3
        EigVec(i,j) = Imoment(3*(i-1)+j)
      END DO
      EigVec(i,i) = EigVec(i,i) - s
    END DO

    EigInfo = 0
    Three = 3

    CALL DSYEV( 'V','U', Three, EigVec, Three, EigVal, EigWrk, SIZE(EigWrk), EigInfo )

    IF (EigInfo /= 0) THEN
      CALL Fatal( Caller, 'DSYEV cannot generate eigen basis')
    END IF

    WRITE( Message,'(A,3ES12.4)') 'Coil inertia eigenvalues:',EigVal
    CALL Info(Caller,Message,Level=10)

    TallCoil = ListGetLogical( Params, 'Coil Geometry Tall', Found)
    IF(.NOT. Found) THEN
      TallCoil = ( ABS(EigVal(2)-EigVal(3)) < 0.01d0 * ABS(EigVal(2)-EigVal(1)) )
      IF( TallCoil ) THEN
      END IF
    END IF

    IF( TallCoil ) THEN
      CALL Info( Caller,'Assuming coil to be tall i.e. axis has minimum inertia')
      CoilNormal = EigVec(:,1)
    ELSE
      CALL Info( Caller,'Assuming coil to be flat i.e. axis has maximum inertia')
      CoilNormal = EigVec(:,3)
    END IF

    ! Check the sign of the normal using the right-hand-rule.
    ! This is not generic but a rule is still a rule
    CP = CrossProduct( CoilCenter, CoilNormal )
    j = 1
    DO i = 2, 3
      IF( ABS( CP(i) ) > ABS( CP(j) ) ) j = i
    END DO
    IF( CP(j) < 0 ) THEN
      CALL Info(Caller,'Inverting sign of coil normal',Level=10)
      CoilNormal = -CoilNormal
    END IF

    CALL TangentDirections(CoilNormal, CoilTangent1, CoilTangent2)

    WRITE( Message,'(A,3ES12.4)') 'Coil axis normal:',CoilNormal
    CALL Info(Caller,Message,Level=7)
    WRITE( Message,'(A,3ES12.4)') 'Coil tangent1:',CoilTangent1
    CALL Info(Caller,Message,Level=10)
    WRITE( Message,'(A,3ES12.4)') 'Coil tangent2:',CoilTangent2
    CALL Info(Caller,Message,Level=10)

    rArray(1:3,1) = CoilNormal
    CALL ListAddConstRealArray( Params,'Coil Normal',3,1,rArray)

  END SUBROUTINE DefineCoilParameters


  ! Chooses bulk nodes which are used to set the artificial boundary conditions
  ! in the middle of the coil. Narrow version where just one layer of connections
  ! is affected. The layer lies on the half plane that leaves the coil axis along
  ! CutDir, and CutNormal points to its positive side. Set 0 is a trial layer.
  !----------------------------------------------------------------------------
  SUBROUTINE ChooseFixedBulkNodesNarrow( Set, SetNo, SelectNodes, CutDir, CutNormal )

    USE ParallelUtils, ONLY: ParallelSumVectorInt

    INTEGER :: SetNo
    INTEGER :: Set(:)
    LOGICAL :: SelectNodes
    REAL(KIND=dp) :: CutDir(3), CutNormal(3)

    TYPE(Mesh_t), POINTER :: Mesh
    REAL(KIND=dp) :: x,y,z,x0,y0
    REAL(KIND=dp) :: r(3),rp(3),MinCut, MaxCut, CutDist(27)
    INTEGER :: t,i,j,k,l,n,ioffset
    LOGICAL :: Found, WrongSide
    TYPE(Element_t), POINTER :: Element
    INTEGER, POINTER :: Indexes(:)


    IF( SetNo > 0 ) CALL Info(Caller,'Choosing fixing nodes for set: '//I2S(SetNo))

    Mesh => Solver % Mesh

    ioffset = 10 * NoCoils


    DO t=1,Mesh % NumberOfBulkElements

      Element => Mesh % Elements(t)
      Indexes => Element % NodeIndexes
      n = Element % Type % NumberOfNodes

      ! Study the elements belonging to the coil under study
      IF( SelectNodes ) THEN
        IF( ANY( CoilIndex(Indexes) /= NoCoils ) ) CYCLE
      END IF

      WrongSide = .FALSE.
      l = 0
      DO k = 1, n
        i = Indexes(k)

        j = Perm(i)
        IF( j == 0 ) CYCLE

        r(1) = Mesh % Nodes % x(i)
        r(2) = Mesh % Nodes % y(i)
        r(3) = Mesh % Nodes % z(i)

        r = r - CoilCenter

        ! Coordinate projected to coil coordinates
        rp(1) = SUM( CutDir * r ) 
        rp(2) = SUM( CutNormal * r ) 
        rp(3) = SUM( CoilNormal * r ) 

        IF( SetNo == 1 ) THEN
          ! This is used to determine "left" and "right" side of the coil
          PotSelect % Values( PotSelect % Perm(i) ) = SUM( SelectDir * r )
        END IF

        ! This element can not be an the interface as it is on the wrong side
        IF( rp(1) < 0 ) THEN
          WrongSide = .TRUE.
          EXIT
        END IF

        l = l + 1
        CutDist(l) = rp(2)
      END DO

      ! If we are on the
      IF(WrongSide) CYCLE

      ! We need at least two nodes for a cut
      IF(l<2) CYCLE

      MaxCut = MAXVAL( CutDist(1:l) )
      MinCut = MINVAL( CutDist(1:l) )

      IF( MaxCut >= -EPSILON( MaxCut) .AND. MinCut <= EPSILON( MinCut)  ) THEN
        l = 0
        DO k=1,n
          i = Indexes(k)
          j = Perm(i)
          IF(j==0) CYCLE
          l = l + 1
          IF( CutDist(l) > 0.0_dp ) THEN
            Set(j) = 2 + ioffset
          ELSE
            Set(j) = -2 - ioffset
          END IF
        END DO
      END IF
    END DO

    i = COUNT(Set<0)
    j = COUNT(Set>0)

    IF( ParEnv % PEs > 1 ) THEN
      ! We must find absolute max values. As no such operation exists we must do it in two phases.
      BLOCK
        INTEGER, ALLOCATABLE :: MinSet(:)
        ALLOCATE(MinSet(SIZE(Set)))
        MinSet = Set
        CALL ParallelSumVectorInt( Solver % Matrix, Set, 2 )
        CALL ParallelSumVectorInt( Solver % Matrix, MinSet, 1)
        WHERE( ABS(MinSet) > Set )
          Set = MinSet
        END WHERE
        DEALLOCATE(MinSet)
      END BLOCK
    END IF

  END SUBROUTINE ChooseFixedBulkNodesNarrow



  ! Colour the Dirichlet layer in Set into its connected pieces, through the
  ! elements of the coil only. Every node of a piece ends up with the largest
  ! global node index of the piece as its label, in serial and in parallel alike.
  ! Returns the number of pieces, exact in parallel too, and the label of the
  ! piece that "Single Coil Cut" keeps: the largest, or with "Select Min Coil
  ! Cut" the smallest.
  !---------------------------------------------------------------------------------
  SUBROUTINE LabelCutPieces( Set, SelectNodes, MeshPiece, NoPieces, KeptPiece )

    USE ParallelUtils, ONLY: ParallelSumVectorInt

    INTEGER :: Set(:)
    LOGICAL :: SelectNodes
    INTEGER :: MeshPiece(:), NoPieces, KeptPiece

    LOGICAL :: Ready, GotAny, Parallel
    INTEGER :: i,j,k,n,t,MinIndex,MaxIndex,Loop,ParLoop,jmax,NoCand
    TYPE(Element_t), POINTER :: Element
    INTEGER, POINTER :: Indexes(:)
    INTEGER, ALLOCATABLE :: pIndexes(:), PrevPiece(:)


    Parallel = ( ParEnv % PEs > 1 )
    ALLOCATE( pIndexes(Mesh % MaxElementNodes), PrevPiece(SIZE(MeshPiece)) )

    MeshPiece = 0

    ! Only set the piece for the nodes that are used by some element
    ! For others the marker will remain zero.
    DO t = 1, Mesh % NumberOfBulkElements
      Element => Mesh % Elements(t)
      Indexes => Element % NodeIndexes
      n = Element % TYPE % NumberOfNodes

      pIndexes(1:n) = Perm(Indexes)

      ! Study the elements belonging to the coil under study
      IF( ANY( pIndexes(1:n) == 0 ) ) CYCLE
      IF( SelectNodes ) THEN
        IF( ANY( CoilIndex(Indexes) /= NoCoils ) ) CYCLE
      END IF
      DO i=1,n
        ! Mark a node in the coil with a unique identifier. We choose the global node index for that.
        ! Then we herit the maximum index within that coil set and can identify different sets.
        IF( Parallel ) THEN
          IF( Set(pIndexes(i)) /= 0 ) MeshPiece(pIndexes(i)) = Mesh % Parallelinfo % GlobalDOFs(Indexes(i))
        ELSE
          IF( Set(pIndexes(i)) /= 0 ) MeshPiece(pIndexes(i)) = Indexes(i)
        END IF
      END DO
    END DO

    NoCand = COUNT(MeshPiece > 0)
    CALL Info(Caller,&
        'Number of candidante nodes in coil '//I2S(NoCand),Level=12)

    IF( Parallel ) THEN
      jmax = ParallelReduction(NoCand,2)
      CALL Info(Caller,&
          'Total number of candidante nodes in coil '//I2S(jmax),Level=12)
    END IF

    ! We go through the elements and set all the piece indexes to minimimum index
    ! until the mesh is unchanged.
    Ready = (NoCand == 0)
    Loop = 0
    ParLoop = 0
100 DO WHILE(.NOT. Ready)
      Ready = .TRUE.

      ! Only the elements of the coil carry the piece index from node to node.
      ! Filtering by node is not enough: an element of the surrounding mesh that
      ! fits in the gap between two turns has all of its nodes on the coil
      ! surface, and it merges the two cuts there into one piece.
      DO t = 1, GetNOFActive()
        Element => GetActiveElement(t)
        Indexes => Element % NodeIndexes
        n = Element % TYPE % NumberOfNodes
        pIndexes(1:n) = Perm(Indexes)

        IF( SelectNodes ) THEN
          IF( ANY( CoilIndex(Indexes(1:n)) /= NoCoils ) ) CYCLE
        END IF

        GotAny = .FALSE.
        DO i=1,n
          j = Perm(Indexes(i))
          IF(j==0) CYCLE
          k = MeshPiece(j)
          IF(k==0) CYCLE
          IF(SelectNodes) THEN
!            IF(CoilIndex(Indexes(i)) /= NoCoils) CYCLE
          END IF
          IF(GotAny) THEN
            MinIndex = MIN(MinIndex,k)
            MaxIndex = MAX(MaxIndex,k)
          ELSE
            MinIndex = k
            MaxIndex = k
            GotAny = .TRUE.
          END IF
        END DO

        IF(.NOT. GotAny) CYCLE
        IF(MinIndex == MaxIndex) CYCLE

        Ready = .FALSE.
        DO i=1,n
          j = Perm(Indexes(i))
          IF(j==0) CYCLE
          k = MeshPiece(j)
          IF(k==0) CYCLE
          IF(SelectNodes) THEN
!            IF(CoilIndex(Indexes(i)) /= NoCoils) CYCLE
          END IF
          MeshPiece(j) = MaxIndex
        END DO
      END DO
      Loop = Loop + 1
    END DO
    CALL Info(Caller,'Coil cut coloring loops: '//I2S(Loop),Level=12)

    IF( NoCand > 0 ) THEN
      MaxIndex = MAXVAL(MeshPiece)
    ELSE
      MaxIndex = 0
    END IF
    MinIndex = MaxIndex


    ! In parallel we might not be ready. The coil cut may be shared at the interface.
    IF( Parallel ) THEN
      PrevPiece = MeshPiece

      ! Take parallel maximum at the interfaces
      CALL ParallelSumVectorInt(Solver % Matrix,MeshPiece,2)

      ! Was there any need to communicate?
      ! If even one node needed to be communicated then repeat the serial algo. 
      j = COUNT( MeshPiece /= PrevPiece )
      k = ParallelReduction(j)

      IF(k > 0 ) THEN
        ParLoop = ParLoop + 1
        CALL Info(Caller,'Continuing after parallel reduction: '//I2S(k),Level=6)
        Ready = .FALSE.
        GOTO 100
      END IF
    END IF
        
    ! One node of each piece carries its own index as the label, and only the
    ! partition that owns it counts it.
    NoPieces = 0
    DO i = 1, Mesh % NumberOfNodes
      j = Perm(i)
      IF( j == 0 ) CYCLE
      IF( MeshPiece(j) == 0 ) CYCLE
      IF( Parallel ) THEN
        IF( Solver % Matrix % ParallelInfo % NeighbourList(j) % Neighbours(1) &
            /= ParEnv % MyPe ) CYCLE
        IF( MeshPiece(j) /= Mesh % ParallelInfo % GlobalDOFs(i) ) CYCLE
      ELSE
        IF( MeshPiece(j) /= i ) CYCLE
      END IF
      NoPieces = NoPieces + 1
    END DO
    NoPieces = ParallelReduction(NoPieces)

    IF( ListGetLogical( Solver % Values,'Select Min Coil Cut',Found ) ) THEN
      KeptPiece = HUGE(KeptPiece)
      IF( ANY( MeshPiece > 0 ) ) KeptPiece = MINVAL( MeshPiece, MeshPiece > 0 )
      KeptPiece = ParallelReduction(KeptPiece,1)
    ELSE
      KeptPiece = ParallelReduction(MAXVAL(MeshPiece),2)
    END IF

  END SUBROUTINE LabelCutPieces


  ! Choose only one cut of the many. There may be many cuts, for example, if the coil
  ! has multiple circles. KeepPiece, when not 0, is the label of the piece to keep
  ! instead of the one the default rule keeps.
  !---------------------------------------------------------------------------------
  SUBROUTINE ChooseCoilCut(Set, SelectNodes, KeepPiece )
    INTEGER :: Set(:)
    LOGICAL :: SelectNodes
    INTEGER :: KeepPiece

    INTEGER :: NoPieces, KeptPiece
    INTEGER, ALLOCATABLE :: MeshPiece(:)

    ALLOCATE( MeshPiece(Solver % Matrix % NumberOfRows) )
    CALL LabelCutPieces( Set, SelectNodes, MeshPiece, NoPieces, KeptPiece )
    IF( KeepPiece > 0 ) KeptPiece = KeepPiece
    CALL Info(Caller,'Number of separate cuts in mesh is '//I2S(NoPieces),Level=5)

    ! Only the nodes tagged above are cleared: the set is shared by all the coils
    ! of the solver, and the pieces of the other coils are not tagged here.
    IF( NoPieces > 1 ) THEN
      WHERE ( MeshPiece > 0 .AND. MeshPiece /= KeptPiece ) Set = 0
    END IF

  END SUBROUTINE ChooseCoilCut


  ! The cut of a closed coil that is cut once. ChooseCoilCut keeps one piece of
  ! the Dirichlet layer, by default the one with the largest node number. When
  ! the half plane runs along a straight part of the loop, such as the return
  ! bar of a helix whose ends both sit at its azimuth, that piece can be a slab
  ! along the wire instead of a cross section: the branch then does not ramp
  ! along the wire, the two branches disagree, and the direction field jumps
  ! where they meet. The layers of half planes all around the coil normal give
  ! the size of a cross section of the wire; a piece is clean when it holds both
  ! sides of the cut and is about that size. Each branch keeps the piece of the
  ! default rule when it is clean and otherwise a clean piece of its half plane.
  ! Only when a half plane of the default orientation has no clean piece, and
  ! "Coil Tangent" does not fix the orientation, do the branches move to other
  ! half planes, as far as possible from those without one.
  !------------------------------------------------------------------------------
  SUBROUTINE ChooseCleanCut( TangentGiven )
    LOGICAL :: TangentGiven

    INTEGER, PARAMETER :: NoCand = 24, MinSeparation = NoCand / 6, MaxPieces = 64
    ! A cross section is about as long as the smallest piece of a typical half
    ! plane; a slab along the wire is several times longer, a sliver shorter.
    REAL(KIND=dp), PARAMETER :: MaxExtentRatio = 1.5_dp, MaxNodeRatio = 3.0_dp
    INTEGER, ALLOCATABLE, TARGET :: TrialSet(:)
    INTEGER, POINTER :: Trial(:)
    INTEGER, ALLOCATABLE :: MeshPiece(:)
    INTEGER :: k, a, b, p, Pieces(NoCand), NoMeasured(NoCand), DefPiece(NoCand), &
        Keep(NoCand), Label(MaxPieces,NoCand), NoPlus(MaxPieces,NoCand), &
        NoMinus(MaxPieces,NoCand), Margin(NoCand), Score, BestScore, BestA, BestB, &
        Sep, Tie, BestTie, pDef, pKeep, NoNodes
    REAL(KIND=dp) :: Dir(3,NoCand), Nrm(3,NoCand), Extent(MaxPieces,NoCand), &
        SmallExtent(NoCand), SmallNodes(NoCand), c, s, RefExtent, RefNodes
    LOGICAL :: Clean(MaxPieces,NoCand), Crossed(NoCand), Good(NoCand), SelectMin, Found
    CHARACTER(LEN=40) :: Verdict

    CutDirA = CoilTangent1
    CutNormalA = CoilTangent2
    CutDirB = -CoilTangent1
    CutNormalB = -CoilTangent2
    SelectDir = CoilTangent1
    KeepPieceA = 0
    KeepPieceB = 0
    IF( .NOT. OneCut ) RETURN

    SelectMin = ListGetLogical( Solver % Values,'Select Min Coil Cut',Found )

    ! Azimuths from Tangent1 towards Tangent2; k and k+NoCand/2 are exact opposites.
    DO k = 1, NoCand/2
      IF( k == 1 ) THEN
        c = 1.0_dp
        s = 0.0_dp
      ELSE IF( k == 1 + NoCand/4 ) THEN
        c = 0.0_dp
        s = 1.0_dp
      ELSE
        c = COS( 2*PI*(k-1)/NoCand )
        s = SIN( 2*PI*(k-1)/NoCand )
      END IF
      Dir(:,k) = c * CoilTangent1 + s * CoilTangent2
      Nrm(:,k) = c * CoilTangent2 - s * CoilTangent1
      Dir(:,k+NoCand/2) = -Dir(:,k)
      Nrm(:,k+NoCand/2) = -Nrm(:,k)
    END DO

    ALLOCATE( TrialSet(nsize), MeshPiece(Solver % Matrix % NumberOfRows) )
    Trial => TrialSet
    DO k = 1, NoCand
      TrialSet = 0
      CALL ChooseFixedBulkNodesNarrow( Trial, 0, SelectNodes, Dir(:,k), Nrm(:,k) )
      CALL LabelCutPieces( Trial, SelectNodes, MeshPiece, Pieces(k), DefPiece(k) )
      ! Largest label first, so the default piece is among those measured.
      NoMeasured(k) = MIN( Pieces(k), MaxPieces )
      IF( Pieces(k) > MaxPieces ) CALL Warn(Caller,'Only the '//I2S(MaxPieces)// &
          ' pieces of largest node number are scored out of '//I2S(Pieces(k)))
      p = HUGE(p)
      DO a = 1, NoMeasured(k)
        p = ParallelReduction( MAXVAL( MeshPiece, MeshPiece < p ), 2 )
        Label(a,k) = p
        CALL MeasureCutPiece( Trial, MeshPiece, p, Dir(:,k), NoNodes, NoPlus(a,k), &
            NoMinus(a,k), Extent(a,k) )
      END DO
    END DO
    DEALLOCATE( TrialSet, MeshPiece )

    ! The smallest piece that holds both sides of the cut, half plane by half plane.
    DO k = 1, NoCand
      Crossed(k) = .FALSE.
      DO a = 1, NoMeasured(k)
        IF( NoPlus(a,k) == 0 .OR. NoMinus(a,k) == 0 ) CYCLE
        IF( Crossed(k) ) THEN
          IF( Extent(a,k) >= SmallExtent(k) ) CYCLE
        END IF
        Crossed(k) = .TRUE.
        SmallExtent(k) = Extent(a,k)
        SmallNodes(k) = 1.0_dp * ( NoPlus(a,k) + NoMinus(a,k) )
      END DO
    END DO
    IF( .NOT. ANY( Crossed ) ) THEN
      CALL Warn(Caller,'No half plane around the normal of coil '//I2S(NoCoils)// &
          ' crosses it: keeping the default cut. Check "Coil Normal" and "Coil Center".')
      RETURN
    END IF
    RefExtent = MedianOf( PACK( SmallExtent, Crossed ) )
    RefNodes = MedianOf( PACK( SmallNodes, Crossed ) )

    ! The default piece when it is clean, else the clean piece the default rule
    ! would pick among the clean ones.
    Keep = 0
    DO k = 1, NoCand
      DO a = 1, NoMeasured(k)
        Clean(a,k) = NoPlus(a,k) > 0 .AND. NoMinus(a,k) > 0 .AND. &
            Extent(a,k) <= MaxExtentRatio * RefExtent .AND. &
            MaxExtentRatio * Extent(a,k) >= RefExtent .AND. &
            NoPlus(a,k) + NoMinus(a,k) <= MaxNodeRatio * RefNodes
        IF( .NOT. Clean(a,k) ) CYCLE
        IF( Keep(k) == 0 ) THEN
          Keep(k) = Label(a,k)
        ELSE IF( SelectMin ) THEN
          Keep(k) = Label(a,k)
        END IF
        IF( Label(a,k) == DefPiece(k) ) THEN
          Keep(k) = DefPiece(k)
          EXIT
        END IF
      END DO
    END DO
    Good = ( Keep > 0 )

    WRITE( Message,'(A,3F7.3,A,ES10.3,A)') 'Cut candidates of coil '//I2S(NoCoils)// &
        ': half planes at azimuths from (',CoilTangent1,'), a cross section is',RefExtent,' long'
    CALL Info(Caller,Message,Level=5)
    DO k = 1, NoCand
      pDef = 0
      pKeep = 0
      DO a = 1, NoMeasured(k)
        IF( Label(a,k) == DefPiece(k) ) pDef = a
        IF( Label(a,k) == Keep(k) ) pKeep = a
      END DO
      IF( pDef == 0 ) CYCLE
      IF( .NOT. Good(k) ) THEN
        Verdict = ': no clean piece'
      ELSE IF( pKeep == pDef ) THEN
        Verdict = ': clean'
      ELSE
        WRITE( Verdict,'(A,I6,A)') ': not clean, keeps',NoPlus(pKeep,k)+NoMinus(pKeep,k),' nodes'
      END IF
      WRITE( Message,'(A,I4,A,I4,A,I7,A,I6,A,I6,A,ES10.3,A)') 'Cut candidate',360*(k-1)/NoCand, &
          ' deg:',Pieces(k),' pieces, the default one of',NoPlus(pDef,k)+NoMinus(pDef,k), &
          ' nodes (',NoPlus(pDef,k),' +,',NoMinus(pDef,k),' -) and length',Extent(pDef,k), &
          TRIM(Verdict)
      CALL Info(Caller,Message,Level=5)
    END DO

    IF( Good(1) .AND. Good(1+NoCand/2) ) THEN
      KeepPieceA = Keep(1)
      KeepPieceB = Keep(1+NoCand/2)
      CALL Info(Caller,'Cut of coil '//I2S(NoCoils)//': default orientation',Level=5)
      RETURN
    END IF

    IF( TangentGiven ) THEN
      KeepPieceA = Keep(1)
      KeepPieceB = Keep(1+NoCand/2)
      IF( .NOT. Good(1) ) CALL Warn(Caller,'Branch A of the cut of coil '//I2S(NoCoils)// &
          ' has no clean cross section of the wire in the half plane of "Coil Tangent": '// &
          'give another "Coil Tangent", or none to have the CoilSolver choose one.')
      IF( .NOT. Good(1+NoCand/2) ) CALL Warn(Caller,'Branch B of the cut of coil '//I2S(NoCoils)// &
          ' has no clean cross section of the wire in the half plane opposite to "Coil Tangent": '// &
          'give another "Coil Tangent", or none to have the CoilSolver choose one.')
      RETURN
    END IF

    ! Steps to the nearest half plane without a clean piece.
    DO k = 1, NoCand
      Margin(k) = NoCand
      DO a = 1, NoCand
        IF( .NOT. Good(a) ) Margin(k) = MIN( Margin(k), ABS(k-a), NoCand-ABS(k-a) )
      END DO
    END DO

    ! Opposite branches as by default, when a pair of them has clean pieces.
    BestA = 0
    BestB = 0
    BestScore = -1
    BestTie = HUGE(BestTie)
    DO a = 1, NoCand
      b = 1 + MODULO( a-1+NoCand/2, NoCand )
      IF( .NOT. ( Good(a) .AND. Good(b) ) ) CYCLE
      Score = MIN( Margin(a), Margin(b) )
      Tie = MIN( a-1, NoCand-a+1 )
      IF( Score > BestScore .OR. ( Score == BestScore .AND. Tie < BestTie ) ) THEN
        BestScore = Score
        BestTie = Tie
        BestA = a
        BestB = b
      END IF
    END DO

    ! Otherwise two half planes far enough apart for each cut to lie where the
    ! other branch is used, the branches switching half way between them.
    IF( BestA == 0 ) THEN
      DO a = 1, NoCand
        IF( .NOT. Good(a) ) CYCLE
        DO b = 1, NoCand
          IF( .NOT. Good(b) ) CYCLE
          Sep = MIN( ABS(a-b), NoCand-ABS(a-b) )
          IF( Sep < MinSeparation ) CYCLE
          Score = MIN( 2*Margin(a), 2*Margin(b), Sep )
          Tie = NoCand * ( NoCand/2 - Sep ) + MIN( a-1, NoCand-a+1 )
          IF( Score > BestScore .OR. ( Score == BestScore .AND. Tie < BestTie ) ) THEN
            BestScore = Score
            BestTie = Tie
            BestA = a
            BestB = b
          END IF
        END DO
      END DO
    END IF

    IF( BestA == 0 ) THEN
      CALL Warn(Caller,'No two half planes at least '//I2S(360*MinSeparation/NoCand)// &
          ' deg apart cross coil '//I2S(NoCoils)//' in a clean cross section of the wire: '// &
          'keeping the default cut. Set "Coil Tangent" and "Coil Center" to put it on one.')
      RETURN
    END IF

    CutDirA = Dir(:,BestA)
    CutNormalA = Nrm(:,BestA)
    CutDirB = Dir(:,BestB)
    CutNormalB = Nrm(:,BestB)
    KeepPieceA = Keep(BestA)
    KeepPieceB = Keep(BestB)
    IF( BestB == 1 + MODULO( BestA-1+NoCand/2, NoCand ) ) THEN
      SelectDir = CutDirA
    ELSE
      SelectDir = ( CutDirA - CutDirB ) / SQRT( SUM( ( CutDirA - CutDirB )**2 ) )
    END IF

    WRITE( Message,'(A,I4,A,I4,A)') 'Cut of coil '//I2S(NoCoils)//' turned: branch A at', &
        360*(BestA-1)/NoCand,' deg, branch B at',360*(BestB-1)/NoCand,' deg'
    CALL Info(Caller,Message,Level=5)

  END SUBROUTINE ChooseCleanCut


  ! Size of one piece of a layer: its nodes on either side, and the larger of its
  ! radial and axial extents in the half plane.
  !------------------------------------------------------------------------------
  SUBROUTINE MeasureCutPiece( Set, MeshPiece, KeptPiece, CutDir, NoNodes, &
      NoPlus, NoMinus, Extent )
    INTEGER :: Set(:)
    INTEGER :: MeshPiece(:), KeptPiece, NoNodes, NoPlus, NoMinus
    REAL(KIND=dp) :: CutDir(3), Extent

    REAL(KIND=dp) :: r(3), Lim(4)
    INTEGER :: i, j, k

    NoPlus = 0
    NoMinus = 0
    Lim = -HUGE(1.0_dp)
    DO i = 1, Mesh % NumberOfNodes
      j = Perm(i)
      IF( j == 0 .OR. KeptPiece == 0 ) CYCLE
      IF( MeshPiece(j) /= KeptPiece ) CYCLE

      r(1) = Mesh % Nodes % x(i) - CoilCenter(1)
      r(2) = Mesh % Nodes % y(i) - CoilCenter(2)
      r(3) = Mesh % Nodes % z(i) - CoilCenter(3)
      Lim(1) = MAX( Lim(1), SUM( CutDir * r ) )
      Lim(2) = MAX( Lim(2), SUM( CoilNormal * r ) )
      Lim(3) = MAX( Lim(3), -SUM( CutDir * r ) )
      Lim(4) = MAX( Lim(4), -SUM( CoilNormal * r ) )

      IF( ParEnv % PEs > 1 ) THEN
        IF( Solver % Matrix % ParallelInfo % NeighbourList(j) % Neighbours(1) &
            /= ParEnv % MyPe ) CYCLE
      END IF
      IF( Set(j) > 0 ) THEN
        NoPlus = NoPlus + 1
      ELSE
        NoMinus = NoMinus + 1
      END IF
    END DO

    NoPlus = ParallelReduction(NoPlus)
    NoMinus = ParallelReduction(NoMinus)
    NoNodes = NoPlus + NoMinus
    DO k = 1, 4
      Lim(k) = ParallelReduction(Lim(k),2)
    END DO
    Extent = 0.0_dp
    IF( NoNodes > 0 ) Extent = MAX( Lim(1) + Lim(3), Lim(2) + Lim(4) )

  END SUBROUTINE MeasureCutPiece


  FUNCTION MedianOf( v ) RESULT( m )
    REAL(KIND=dp) :: v(:), m

    REAL(KIND=dp) :: w(SIZE(v)), t
    INTEGER :: i, j, n

    n = SIZE(v)
    w = v
    DO i = 2, n
      t = w(i)
      j = i - 1
      DO WHILE( j >= 1 )
        IF( w(j) <= t ) EXIT
        w(j+1) = w(j)
        j = j - 1
      END DO
      w(j+1) = t
    END DO
    IF( MODULO(n,2) == 1 ) THEN
      m = w((n+1)/2)
    ELSE
      m = 0.5_dp * ( w(n/2) + w(n/2+1) )
    END IF
  END FUNCTION MedianOf

  
  ! Choose end nodes as assigned by "Coil Start" and "Coil End" flags.
  ! The result of this imitate the previous routine in order to be able
  ! to use the same way to computed the resulting currents.
  !--------------------------------------------------------------------
  SUBROUTINE ChooseFixedEndNodes( Set )

    INTEGER :: Set(:)

    TYPE(Mesh_t), POINTER :: Mesh
    INTEGER, POINTER :: Indexes(:)
    INTEGER :: t,i,j,k,nminus,nplus,ioffset
    TYPE(ValueList_t), POINTER :: BC
    LOGICAL :: Found

    Set = 0
    ioffset = 10 * NoCoils

    Mesh => Solver % Mesh


    DO t=Mesh % NumberOfBulkElements + 1, &
         Mesh % NumberOfBulkElements + Mesh % NumberOfBoundaryElements

       Element => Mesh % Elements(t)
       Model % CurrentElement => Element
       Indexes => Element % NodeIndexes

       IF( ANY( Perm( Indexes ) == 0 ) ) CYCLE

       BC => GetBC(Element)
       IF( ListGetLogical( BC,'Coil Start',Found ) ) THEN
          Set( Perm( Indexes ) ) = 2 + ioffset
       ELSE IF( ListGetLogical( BC,'Coil End',Found ) ) THEN
          Set( Perm( Indexes ) ) = -2 - ioffset
       END IF
    END DO

  END SUBROUTINE ChooseFixedEndNodes


  ! Count the nodes that will be used to set the fixing nodes
  !----------------------------------------------------------
  SUBROUTINE CountFixingNodes( Set, SetNo )

    INTEGER :: Set(:)
    INTEGER :: SetNo
    INTEGER :: i,j,nplus,nminus


    ! Just count the nodes set
    IF( ParEnv % PEs == 1 ) THEN
      nplus = COUNT( Set > 0  )
      nminus = COUNT( Set < 0  )
    ELSE
      nplus = 0
      nminus = 0
      DO i=1,nsize
        IF( Solver % Matrix % ParallelInfo % NeighbourList(i) % Neighbours(1) &
            /= ParEnv % MyPe ) CYCLE
        IF( Set(i) > 0 ) THEN
          nplus = nplus + 1
        ELSE IF( Set(i) < 0 ) THEN
          nminus = nminus + 1
        END IF
      END DO
      nplus = ParallelReduction( nplus )
      nminus = ParallelReduction( nminus )
    END IF

    CALL Info(Caller,'Set'//I2S(SetNo)//' : '&
        //I2S(nplus)//' +nodes and ' &
        //I2S(nminus)//' -nodes')

    IF( nplus == 0 .OR. nminus == 0 ) THEN
      CALL Warn(Caller,'Cannot set Dirichlet conditions with this set')
    END IF

  END SUBROUTINE CountFixingNodes




  ! Assembly the potential equation related to the dummy potential
  !------------------------------------------------------------------------------
  SUBROUTINE LocalPotMatrix( Element, n, nd )
    !------------------------------------------------------------------------------
    INTEGER :: n, nd
    TYPE(Element_t), TARGET :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),DetJ,Weight,LoadAtIP,GradAtIp(3), &
        FixAtIp, AbsGradAtIp, CondAtIp(3), DistGradAtIp(3),AbsDistGradAtIp,AbsCondAtIp
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd), NodalPot(n), &
        NodalFix(n), NodalDist(n),DotProd, ElCond(n)
    LOGICAL :: Stat,Found, GotElCond
    INTEGER :: i,t,p,q
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    TYPE(ValueList_t), POINTER :: Material
    SAVE Nodes
    !------------------------------------------------------------------------------

    CALL GetElementNodes( Nodes )
    STIFF = 0._dp
    FORCE = 0._dp

    Material => GetMaterial( Element )

    IF( UseUnityCond ) THEN
      GotElCond = .FALSE.
    ELSE
      ElCond(1:n) = GetReal( Material, CondName, GotElCond )
    END IF

    IF( CoilParts == 1 ) THEN
      NodalPot(1:n) = PotVar % Values( Perm( Element % NodeIndexes ) )
    ELSE
      IF( MINVAL( PotSelect % Values( PotSelect % Perm(Element % NodeIndexes)) ) > 0.0_dp ) THEN
        NodalPot(1:n) = PotVarB % Values( Perm( Element % NodeIndexes ) )
      ELSE
        NodalPot(1:n) = PotVarA % Values( Perm( Element % NodeIndexes ) )
      END IF
    END IF

    IF( iter > 1 ) THEN
      NodalFix(1:n) = FixVar % Values( Perm( Element % NodeIndexes(1:n) ) )
    END IF

    IF( UseDistance ) THEN
      NodalDist(1:n) = DistVar % Values( DistVar % Perm( Element % NodeIndexes(1:n) ) )
    END IF

    ! Numerical integration:
    !----------------------
    IP = GaussPoints( Element )
    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx )

      CondAtIp = 1.0_dp
      IF( iter > 1 ) THEN
        FixAtIp = SUM( Basis(1:n) * NodalFix(1:n) )
        IF( CoilAnisotropic .AND. FixBody(Element % BodyId) ) THEN
          DO i=1,3
            GradAtIP(i) = SUM( dBasisdx(1:n,i) * NodalPot(1:n) )
          END DO
          AbsGradAtIp = SQRT( SUM( GradAtIp ** 2 ) )
          CondAtIp = ABS( GradAtIp ) / AbsGradAtIp
        END IF
      ELSE
        FixAtIp = 1.0_dp
      END IF


      ! If distance from the tangential walls is used then
      ! remove from conductivity the normal component.
      ! The normal vector is defined as the gradient of distance.
      ! As it can in center of coil be less than zero because it is
      ! poorly defined, normalize the vector only if its larger.
      ! At center the model could therefore be more isotropic.
      !-------------------------------------------------------------
      IF( UseDistance ) THEN
        DO i=1,3
          DistGradAtIP(i) = SUM( dBasisdx(1:n,i) * NodalDist(1:n) )
        END DO
        AbsDistGradAtIp = SQRT( SUM( DistGradAtIp ** 2 ) )

        AbsCondAtIp = SQRT(SUM( CondAtIP**2 ))
        DotProd = SUM( CondAtIp * DistGradAtIp ) / ( AbsDistGradAtIp * SQRT(3.0) )

        IF( AbsDistGradAtIp > 1.0_dp ) THEN
          DistGradAtIp = DistGradAtIp / AbsDistGradAtIp
        END IF

        CondAtIp = CondAtIp - DotProd * DistGradAtIp
      END IF

      IF( GotElCond ) THEN
        CondAtIP = SUM( Basis(1:n) * ElCond(1:n) ) * FixAtIp * CondAtIp
      ELSE
        CondAtIP = FixAtIp * CondAtIp
      END IF


      Weight = IP % s(t) * DetJ

      ! diffusion term (Cond*grad(u),grad(v)):
      ! -----------------------------------
      DO p=1,nd
        DO q=1,nd
          DO i=1,dim
            STIFF(p,q) = STIFF(p,q) + Weight * &
                CondAtIp(i) * dBasisdx(p,i) * dBasisdx(q,i)
          END DO
        END DO
      END DO
    END DO

    CALL DefaultUpdateEquations(STIFF,FORCE)
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalPotMatrix
!------------------------------------------------------------------------------


! Assembly the equation for the fixing coefficient
!------------------------------------------------------------------------------
  SUBROUTINE LocalFixMatrix( Element, n, nd )
!------------------------------------------------------------------------------
    INTEGER :: n, nd
    TYPE(Element_t), TARGET :: Element
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: diff_coeff(n), AbsGradAtIp, Weight, Dreg, AbsCondAtIp
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),DetJ,LoadAtIP,GradAtIp(3),DistGradAtIp(3)
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd),NodalPot(nd),NodalDist(nd)
    LOGICAL :: Stat,Found
    INTEGER :: i,t,p,q
    TYPE(GaussIntegrationPoints_t) :: IP

    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
!------------------------------------------------------------------------------

    CALL GetElementNodes( Nodes )
    STIFF = 0._dp
    FORCE = 0._dp

    IF( CoilParts == 1 ) THEN
      NodalPot(1:n) = PotVar % Values( Perm( Element % NodeIndexes ) )
    ELSE
      IF( MINVAL( PotSelect % Values( PotSelect % Perm(Element % NodeIndexes)) ) > 0.0_dp ) THEN
        NodalPot(1:n) = PotVarB % Values( Perm( Element % NodeIndexes ) )
      ELSE
        NodalPot(1:n) = PotVarA % Values( Perm( Element % NodeIndexes ) )
      END IF
    END IF

    IF( UseDistance ) THEN
       NodalDist(1:n) = DistVar % Values( DistVar % Perm( Element % NodeIndexes ) )
    END IF

    diff_coeff(1:n) = GetReal(Params,'CFix Diffusion',Found)

    !Numerical integration:
    !----------------------
    IP = GaussPoints( Element )
    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
              IP % W(t), detJ, Basis, dBasisdx )

      ! By construction the r.h.s. should be one
      !------------------------------------------
      LoadAtIP = 1.0_dp

      DO i=1,3
         GradAtIP(i) = SUM( dBasisdx( 1:nd, i) * NodalPot(1:nd) )
      END DO

      IF( UseDistance ) THEN
         DO i=1,3
            DistGradAtIP(i) = SUM( dBasisdx(1:n,i) * NodalDist(1:n) )
         END DO
         GradAtIp = GradAtIp - SUM( GradAtIp * DistGradAtIp ) * DistGradAtIp
      END IF

      AbsGradAtIp = SQRT( SUM( GradAtIp**2) )
      ! A coil left out of the fix gets a constant field here. Its value does not matter for
      ! the coil, which keeps the first pass; one of the order of the field in the other
      ! coils keeps the linear solves they share well scaled.
      IF( .NOT. FixBody(Element % BodyId) ) AbsGradAtIp = FixGrad

      Dreg = SUM( Basis(1:nd) * Diff_Coeff(1:nd) )

      Weight = IP % s(t) * DetJ

      ! diffusion term (D*grad(u),grad(v)):
      ! -----------------------------------
      STIFF(1:nd,1:nd) = STIFF(1:nd,1:nd) + Weight * &
             Dreg * MATMUL( dBasisdx, TRANSPOSE( dBasisdx ) )

      DO p=1,nd
        DO q=1,nd
          STIFF(p,q) = STIFF(p,q) + Weight * AbsGradAtIp * Basis(q) * Basis(p)
        END DO
      END DO

      FORCE(1:nd) = FORCE(1:nd) + Weight * LoadAtIP * Basis(1:nd)
    END DO

    CALL DefaultUpdateEquations(STIFF,FORCE)
!------------------------------------------------------------------------------
  END SUBROUTINE LocalFixMatrix
!------------------------------------------------------------------------------


! Assembly the equation for the flux component
!------------------------------------------------------------------------------
  SUBROUTINE LocalFluxMatrix( Element, n, nd, dimi  )
!------------------------------------------------------------------------------
    INTEGER :: n, nd, dimi
    TYPE(Element_t), TARGET :: Element
!------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),Weight,DetJ,LoadAtIP,FixAtIp, &
         GradAtIp(3),AbsGradAtIp,CondAtIp(3),DistGradAtIp(3),AbsDistGradAtIp, &
         AbsCondAtIp,DotProd
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd),NodalPot(nd),&
         NodalFix(nd),NodalDist(nd),Elcond(nd)
    LOGICAL :: Stat, GotElCond, Erroneous
    INTEGER :: i,t,p,q
    INTEGER :: pivot(nd)
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    TYPE(ValueList_t), POINTER :: Material

    SAVE Nodes
!------------------------------------------------------------------------------


    Material => GetMaterial( Element )

    IF( UseUnityCond ) THEN
      GotElCond = .FALSE.
    ELSE
      ElCond(1:n) = GetReal( Material, CondName, GotElCond )
    END IF

    CALL GetElementNodes( Nodes )
    STIFF = 0._dp
    FORCE = 0._dp

    IF( CoilParts == 1 ) THEN
      NodalPot(1:n) = PotVar % Values( Perm( Element % NodeIndexes ) )
    ELSE
      IF( MINVAL( PotSelect % Values( PotSelect % Perm(Element % NodeIndexes)) ) > 0.0_dp ) THEN
        NodalPot(1:n) = PotVarB % Values( Perm( Element % NodeIndexes ) )
      ELSE
        NodalPot(1:n) = PotVarA % Values( Perm( Element % NodeIndexes ) )
      END IF
    END IF

    IF( FixConductivity ) THEN
      NodalFix(1:n) = FixVar % Values( Perm( Element % NodeIndexes ) )
    END IF

    IF( UseDistance ) THEN
      NodalDist(1:n) = DistVar % Values( DistVar % Perm( Element % NodeIndexes ) )
    END IF

    !Numerical integration:
    !----------------------
    IP = GaussPoints( Element )
    DO t=1,IP % n
      ! Basis function values & derivatives at the integration point:
      !--------------------------------------------------------------
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
              IP % W(t), detJ, Basis, dBasisdx )


      DO i=1,3
        GradAtIP(i) = SUM( dBasisdx(1:n,i) * NodalPot(1:n) )
      END DO

      CondAtIp = 1.0_dp
      IF( FixConductivity ) THEN
        FixAtIp = SUM( Basis(1:n) * NodalFix(1:n) )
        IF( CoilAnisotropic .AND. FixBody(Element % BodyId) ) THEN
          AbsGradAtIp = SQRT( SUM( GradAtIp ** 2 ) )
          CondAtIp = ABS( GradAtIp ) / AbsGradAtIp
        END IF
      ELSE
        FixAtIp = 1.0_dp
      END IF

      IF( UseDistance ) THEN
        DO i=1,3
          DistGradAtIP(i) = SUM( dBasisdx(1:n,i) * NodalDist(1:n) )
        END DO
        AbsDistGradAtIp = SQRT( SUM( DistGradAtIp ** 2 ) )

        AbsCondAtIp = SQRT(SUM( CondAtIP**2 ))
        DotProd = SUM( CondAtIp * DistGradAtIp ) / ( AbsDistGradAtIp * SQRT(3.0) )

        IF( AbsDistGradAtIp > 1.0_dp ) THEN
          DistGradAtIp = DistGradAtIp / AbsDistGradAtIp
        END IF

        CondAtIp = CondAtIp - DotProd * DistGradAtIp
      END IF


      IF( GotElCond ) THEN
        CondAtIP = SUM( Basis(1:n) * ElCond(1:n) ) * FixAtIp * CondAtIp
      ELSE
        CondAtIP = FixAtIp * CondAtIp
      END IF


      LoadAtIp = CondAtIp(dimi) * GradAtIp(dimi)

      Weight = IP % s(t) * DetJ

      DO p=1,nd
        DO q=1,nd
          STIFF(p,q) = STIFF(p,q) + Weight * Basis(q) * Basis(p)
        END DO
      END DO

      FORCE(1:nd) = FORCE(1:nd) + Weight * LoadAtIP * Basis(1:nd)
    END DO

    CALL DefaultUpdateEquations(STIFF,FORCE)

    IF( ASSOCIATED( FluxVarE ) ) THEN
      CALL LUdecomp(STIFF,nd,pivot,Erroneous)
      IF (Erroneous) CALL Fatal('LocalFluxMatrix', 'LU-decomposition fails')
      CALL LUSolve(nd,STIFF,FORCE,pivot)
      FluxVarE % Values(FluxVarE % Perm(Element % DGIndexes(1:nd))) = FORCE(1:nd)
    END IF

!------------------------------------------------------------------------------
  END SUBROUTINE LocalFluxMatrix
!------------------------------------------------------------------------------


  ! Assembly the potential equation related to Jfix field with divergence of
  ! elemental coil current as source.
  !-------------------------------------------------------------------------
  SUBROUTINE LocalCorrMatrix( Element, n, nd )
    !------------------------------------------------------------------------------
    INTEGER :: n, nd
    TYPE(Element_t), TARGET :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),DetJ,Weight,L(3),Lfix(3,nd)
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd)
    LOGICAL :: Stat,Found
    INTEGER :: i,t,p,q
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    TYPE(ValueList_t), POINTER :: Material
    SAVE Nodes
    !------------------------------------------------------------------------------

    CALL GetElementNodes( Nodes )
    STIFF = 0._dp
    FORCE = 0._dp

    ! Current density at nodes
    DO i=1,n
      j = FluxVarE % Perm( Element % DGIndexes(i) )
      Lfix(1:3,i) = FluxVarE % Values( 3*j-2: 3*j )
    END DO

    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx )
      Weight = IP % s(t) * detJ

      ! Current density at integration point
      L = MATMUL(Lfix(1:3,1:n),Basis(1:n))

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + Weight * SUM(dBasisdx(q,:)*dBasisdx(p,:))
        END DO
        FORCE(p) = FORCE(p) + SUM(L * dBasisdx(p,:)) * Weight
      END DO
    END DO

    CALL DefaultUpdateEquations(STIFF,FORCE)
    !------------------------------------------------------------------------------
  END SUBROUTINE LocalCorrMatrix
!------------------------------------------------------------------------------

  ! Correct the current elementwise to be divergence free.
  ! This is done by solving elementwise the fixing currents.
  !------------------------------------------------------------------------------
  SUBROUTINE LocalCorrCurrent( Element, n, nd )
    !------------------------------------------------------------------------------
    INTEGER :: n, nd
    TYPE(Element_t), TARGET :: Element
    !------------------------------------------------------------------------------
    REAL(KIND=dp) :: Basis(nd),dBasisdx(nd,3),NodalPot(nd),DetJ,Weight
    REAL(KIND=dp) :: STIFF(nd,nd), FORCE(nd,3),x(nd)
    INTEGER :: pivot(nd)
    LOGICAL :: Stat,Found,Erroneous
    INTEGER :: i,j,k,t,p,q
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes
    SAVE Nodes
    !------------------------------------------------------------------------------

    CALL GetElementNodes( Nodes )
    STIFF = 0._dp
    FORCE = 0._dp


    NodalPot(1:n) = Solver % Variable % Values( Perm( Element % NodeIndexes ) )

    ! Numerical integration:
    !----------------------
    IP = GaussPoints( Element )
    DO t=1,IP % n
      stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
          IP % W(t), detJ, Basis, dBasisdx )
      Weight = IP % s(t) * detJ

      DO p=1,n
        DO q=1,n
          STIFF(p,q) = STIFF(p,q) + Weight * Basis(p) * Basis(q)
        END DO
        ! Source for each coordinate direction
        DO k=1,3
          FORCE(p,k) = FORCE(p,k) + Weight * Basis(p) * SUM(dBasisdx(1:n,k)*NodalPot(1:n))
        END DO
      END DO
    END DO


    CALL LUdecomp(STIFF,n,pivot,Erroneous)
    IF (Erroneous) CALL Fatal('LocalCorrCurrent', 'LU-decomposition fails')
    ! Fixing for each coordinate direction
    DO k=1,3
      x = FORCE(1:n,k)
      CALL LUSolve(n,STIFF,x,pivot)

      DO i=1,n
        j = FluxVarE % Perm( Element % DGIndexes(i) )
        FluxVarE % Values( 3*(j-1)+k) = FluxVarE % Values( 3*(j-1)+k) - x(i)
      END DO
    END DO

    !------------------------------------------------------------------------------
  END SUBROUTINE LocalCorrCurrent
!------------------------------------------------------------------------------



! Scale the potential such that the total current is the desired one.
! The scaling uses the feature where the nodal current is computed from
! r=Ax-b where the components of r are the nodal currents corresponding to
! the enforces Dirichlet conditions.
!-----------------------------------------------------------------------------
  SUBROUTINE ScalePotential()

    REAL(KIND=dp) :: InitialCurrent,WantedCurrent,possum, negsum, sumerr
    INTEGER :: i,j,k,Coil,nsize,posi,negi, sgn
    LOGICAL :: DoIt, Fail
    CHARACTER(LEN=MAX_NAME_LEN) :: MultName

    CALL Info(Caller,'Performing scaling of potential for desired current for '//I2S(NoCoils)//' coil',Level=30)

    nsize = SIZE( LoadVar % Perm )
    Fail = .FALSE.

    DO Coil = 1, NoCoils
      ! A coil left out of the fix has the potential and the multiplier of the first pass.
      IF( iter > 1 .AND. .NOT. FixCoil(Coil) ) CYCLE

      IF( NoCoils > 1 ) THEN
        CALL Info(Caller,'Scaling coil number: '//I2S(Coil))
      END IF

      ! Evaluate the positive and negative currents
      ! As the total current vanishes these should be roughly the same
      ! but with different signs.
      possum = 0.0_dp
      negsum = 0.0_dp
      posi = 0
      negi = 0

      DO i=1,nsize
        j = LoadVar % Perm(i)
        IF( j == 0 ) CYCLE

        IF( ParEnv % PEs > 1 ) THEN
          IF( Solver % Matrix % ParallelInfo % Neighbourlist(j) % Neighbours(1) &
              /= ParEnv % MyPe ) CYCLE
        END IF

        IF( NoCoils > 1 ) THEN
          IF( CoilIndex(i) /= Coil ) CYCLE
        END IF

        ! Note that the narrow part of the gap is omitted and here only
        ! currents related to the outer parts of the gap (with |sgn|=2)
        ! are accounted for.
        sgn = Set(j)
        IF( sgn == 0 ) CYCLE

        IF( MODULO(sgn,10) == 2  ) THEN
          possum = possum + LoadVar % Values(j)
          posi = posi + 1
        ELSE IF( MODULO(sgn,10)-10 == -2 ) THEN
          negsum = negsum + LoadVar % Values(j)
          negi = negi + 1
        END IF
      END DO

      IF( ParEnv % PEs > 1 ) THEN
        possum = ParallelReduction( possum )
        negsum = ParallelReduction( negsum )
      END IF

      WRITE (Message,'(A,I6,ES12.4)') 'Positive coil currents:',posi,possum
      CALL Info(Caller,Message,Level=12)

      WRITE (Message,'(A,I6,ES12.4)') 'Negative coil currents:',negi,negsum
      CALL Info(Caller,Message,Level=12)


      DoIt = .TRUE.

      IF( ABS( possum ) < EPSILON( possum ) ) THEN
        CALL Warn(Caller,'No positive current sources on coil '//I2S(Coil)//' end!')
        DoIt = .FALSE.
      END IF
      IF( ABS( negsum ) < EPSILON( negsum ) ) THEN
        CALL Warn(Caller,'No negative current sources on coil '//I2S(Coil)//' end!')
        DoIt = .FALSE.
      END IF

      IF(.NOT. DoIt) THEN
        CALL Warn(Caller,'Crappy potentials in coil '//I2S(Coil))
        Fail = .TRUE.
        CYCLE
      END IF


      sumerr = 2.0 * ABS( ABS( possum ) - ABS( negsum ) )  / (ABS( possum ) + ABS( negsum ) )
      WRITE (Message,'(A,ES12.4)') 'Discrepancy of start and end coil currents: ',sumerr
      CALL Info(Caller,Message,Level=7)

      IF( sumerr > 0.5 ) THEN
        CALL Warn(Caller,'Positive and negative sums differ quite a bit!')
      END IF

      InitialCurrent = ( possum - negsum ) / 2.0

      WRITE( Message,'(A,ES12.4)') 'Initial coil current for coil '&
          //I2S(Coil)//':',InitialCurrent
      CALL Info(Caller,Message,Level=5)


      ! Scale the potential such that the current is as desired
      ! The current scales linearly with the potential.
      ! Why: the passes before the last only give the next one its fixing field, so there a
      ! coil gets one ampere. Before: it got its own current, and the field goes with one
      ! over that. As all coils share one linear system, a coil with a current close to zero,
      ! such as a sine at its zero crossing, spoiled the currents of the others, and one
      ! without current stopped the run (DEV-1747). Limits: in coils with the fix "CoilPot"
      ! now goes with the current, where it went with a higher power of it; with one ampere
      ! it is as before.
      WantedCurrent = DesiredCoilCurrent(Coil)
      IF( iter < MaxNonlinIter .AND. FixCoil(Coil) ) WantedCurrent = 1.0_dp
      Coeff = WantedCurrent / InitialCurrent

      WRITE( Message,'(A,ES12.4)') 'Coil potential multiplier:',Coeff
      CALL Info(Caller,Message,Level=5)

      IF( FixCoil(Coil) ) FixGrad = MAX( FixGrad, ABS( Coeff ) )

      ! Closed-coil circuit components use this potential as a direction
      ! field of unit circulation, so they have to be able to undo this scaling.
      ! Part 2 (CoilPotB) is cut elsewhere and gets its own multiplier.
      IF( Part == 2 ) THEN
        MultName = 'Coil Potential Multiplier B'
      ELSE
        MultName = 'Coil Potential Multiplier'
      END IF
      IF( CoilCompInd(Coil) > 0 ) THEN
        CALL ListAddConstReal( Model % Components(CoilCompInd(Coil)) % Values, &
            MultName, Coeff )
      ELSE
        CALL ListAddConstReal( Params, MultName, Coeff )
      END IF

      IF( NoCoils == 1 ) THEN
        PotVar % Values = Coeff * PotVar % Values
      ELSE
        DO i=1,nsize
          IF( CoilIndex(i) == Coil ) THEN
            j = PotVar % Perm(i)
            IF( j == 0 ) CYCLE
            PotVar % Values( j ) = Coeff * PotVar % Values( j )
          END IF
        END DO
      END IF
    END DO

    IF(Fail) THEN
      CALL Fatal(Caller,'Scaling of potential failed!')
    END IF

    CALL Info(Caller,'Scaling of potential finished',Level=30)


  END SUBROUTINE ScalePotential



! Normalize the current density to a given length
! When using this feature the potential can no longer be used
! to obtain the same effective current.
!------------------------------------------------------------------------------
  SUBROUTINE NormalizeCurrentDensity()
!------------------------------------------------------------------------------
    INTEGER :: n, nd, dimi
    TYPE(Element_t), POINTER :: Element
    REAL(KIND=dp) :: Weight,DetJ,LocalCurr(3),AbsCurr,ScaleCurr,&
        TotCurr,TotVol,TargetDensity,alpha
    REAL(KIND=dp), ALLOCATABLE :: Basis(:),NodalCurr(:,:)
    LOGICAL :: Stat
    INTEGER :: i,elem,t,Coil
    TYPE(GaussIntegrationPoints_t) :: IP
    TYPE(Nodes_t) :: Nodes

    SAVE Nodes
!------------------------------------------------------------------------------

    IF( .NOT. ANY(NormalizeCoil ) ) THEN
      CALL Info(Caller,'No normalization of current requested!',Level=20)
      RETURN
    END IF

    CALL Info(Caller,'Normalizing current density (as for stranded coil)',Level=5)

    n = Mesh % MaxElementNodes
    ALLOCATE( Basis(n), NodalCurr(3,n) )

    ! Current densties to be computed
    FluxVar => VariableGet( Mesh % Variables,'CoilCurrent')
    FluxVarE => VariableGet( Mesh % Variables,'CoilCurrent E')

    IF( .NOT. ( ASSOCIATED( FluxVar ) .OR. ASSOCIATED( FluxVarE ) ) ) THEN
      CALL Fatal(Caller,'CoilCurrent (nodal and elemental) not associated!')
    END IF

    DO Coil = 1, NoCoils

      IF( .NOT. NormalizeCoil(Coil) ) CYCLE

      ! Current is already scaled, but we don't know the desired current density
      ! Let's assume that the average current density is a good candidate
      !--------------------------------------------------------------------------
      IF( .NOT. GotDens(Coil) .AND. GotCurr(Coil) ) THEN

        TotVol = 0.0_dp
        TotCurr = 0.0_dp
        NodalCurr = 0.0_dp
        LocalCurr = 0.0_dp

        Active = GetNOFActive()
        DO elem=1,Active
          Element => GetActiveElement(elem)
          n  = GetElementNOFNodes()
          nd = GetElementNOFDOFs()

          IF( NoCoils > 1 ) THEN
            IF( ANY( CoilIndex( Element % NodeIndexes ) /= Coil ) ) CYCLE
          END IF

          CALL GetElementNodes( Nodes )

          IF( ASSOCIATED( FluxVarE ) ) THEN
            DO dimi=1,dim
              NodalCurr(dimi,1:n) = FluxVarE % Values( dim*(FluxVarE % Perm( Element % DGIndexes )-1) + dimi )
            END DO
          ELSE
            DO dimi=1,dim
              NodalCurr(dimi,1:n) = FluxVar % Values( dim*(FluxVar % Perm( Element % NodeIndexes )-1) + dimi )
            END DO
          END IF

          ! Numerical integration:
          !----------------------
          IP = GaussPoints( Element )
          DO t=1,IP % n
            stat = ElementInfo( Element, Nodes, IP % U(t), IP % V(t), &
                IP % W(t), detJ, Basis )

            DO dimi=1,dim
              LocalCurr(dimi) = SUM( Basis(1:n) * NodalCurr(dimi,1:n) )
            END DO
            AbsCurr = SQRT( SUM( LocalCurr(1:dim)**2 ) )

            Weight = IP % s(t) * DetJ

            TotVol = TotVol + Weight
            TotCurr = TotCurr + Weight * AbsCurr
          END DO
        END DO

        IF( ParEnv % PEs > 1 ) THEN
          TotCurr = ParallelReduction( TotCurr )
          TotVol = ParallelReduction( TotVol )
        END IF

        TargetDensity = TotCurr / TotVol

        WRITE( Message,'(A,ES12.4)') 'Average current density:',TargetDensity
        CALL Info(Caller,Message)
      ELSE
        TargetDensity = DesiredCurrentDensity(Coil)
        WRITE( Message,'(A,ES12.4)') 'Desired current density:',TargetDensity
      END IF


      IF( ASSOCIATED( FluxVar ) ) THEN
        ! Now perform the normalization of the nodal field
        DO i = 1, Solver % Mesh % NumberOfNodes
          IF( NoCoils > 1 ) THEN
            IF( CoilIndex(i) /= Coil ) CYCLE
          END IF
          j = FluxVar % Perm(i)
          IF( j == 0 ) CYCLE

          LocalCurr(1:dim) = FluxVar % Values( dim*(j-1)+1: dim*(j-1)+dim )

          alpha = CoilHelicity(Coil)
          IF(ABS(alpha) > TINY(alpha) ) THEN
            AbsCurr = SQRT( SUM( LocalCurr(1:dim) ** 2 ) )
            LocalCurr = LocalCurr + alpha * AbsCurr * CoilNormals(Coil,:)
          END IF

          AbsCurr = SQRT( SUM( LocalCurr(1:dim) ** 2 ) )
          IF( AbsCurr > TINY( AbsCurr ) ) THEN
            ScaleCurr = TargetDensity / AbsCurr
            FluxVar % Values( dim*(j-1)+1: dim*(j-1)+dim ) = &
                ScaleCurr * LocalCurr(1:dim)
          END IF
        END DO
      END IF

      IF( ASSOCIATED( FluxVarE ) ) THEN
        ! Now perform the normalization of the elemental field
        Active = GetNOFActive()
        DO elem=1,Active
          Element => GetActiveElement(elem)
          n  = GetElementNOFNodes()
          IF( NoCoils > 1 ) THEN
            IF( ANY( CoilIndex( Element % NodeIndexes ) /= Coil ) ) CYCLE
          END IF

          DO i=1,n
            j = FluxVarE % Perm( Element % DGIndexes(i) )
            IF( j == 0 ) CYCLE

            LocalCurr(1:dim) = FluxVarE % Values( dim*(j-1)+1: dim*(j-1)+dim )

            alpha = CoilHelicity(Coil)
            IF(ABS(alpha) > TINY(alpha) ) THEN
              AbsCurr = SQRT( SUM( LocalCurr(1:dim) ** 2 ) )
              LocalCurr = LocalCurr + alpha * AbsCurr * CoilNormals(Coil,:)
            END IF

            AbsCurr = SQRT( SUM( LocalCurr(1:dim) ** 2 ) )
            IF( AbsCurr > TINY( AbsCurr ) ) THEN
              ScaleCurr = TargetDensity / AbsCurr
              FluxVarE % Values( dim*(j-1)+1: dim*(j-1)+dim ) = &
                  ScaleCurr * LocalCurr(1:dim)
            END IF
          END DO
        END DO
      END IF

    END DO

    IF( InfoActive(30) ) THEN
      IF( ASSOCIATED( FLuxVar ) ) THEN
        CALL VectorValuesRange(FluxVar % Values,SIZE(FluxVar % Values),'Current density')
      END IF
      IF( ASSOCIATED( FLuxVare ) ) THEN
        CALL VectorValuesRange(FluxVare % Values,SIZE(FluxVare % Values),'Current density e')
      END IF
    END IF


!------------------------------------------------------------------------------
  END SUBROUTINE NormalizeCurrentDensity
!------------------------------------------------------------------------------

!------------------------------------------------------------------------------
END SUBROUTINE CoilSolver
!------------------------------------------------------------------------------



! Returns the coil potential in the case of closed coil if it should be rather
! used as a potential value than a current. The potential consists of two parts
! and is not continuous but it's gradient should be continuous.
!------------------------------------------------------------------------------

FUNCTION CoilPotential( Model, n, t ) RESULT(f)

  USE DefUtils

  IMPLICIT NONE

  TYPE(Model_t) :: Model
  INTEGER :: n
  REAL(KIND=dp) :: t,f

  LOGICAL :: Visited = .FALSE., Found
  TYPE( Variable_t), POINTER :: PotA, PotB, PotP, PotSelect => NULL()
  TYPE(Element_t), POINTER :: Element, PrevElement => NULL()
  REAL(KIND=dp) :: xmin

  SAVE Visited, PotA, PotB, PotP, PotSelect, PrevElement

  IF( .NOT. Visited ) THEN
    PotA => VariableGet( Model % Mesh % Variables,'CoilPot' )
    PotP => PotA

    PotB => VariableGet( Model % Mesh % Variables,'CoilPotB' )
    PotSelect => VariableGet( Model % Mesh % Variables,'PotSelect' )

    Visited = .TRUE.
  END IF

  IF( ASSOCIATED( PotSelect ) ) THEN
    Element => Model % CurrentElement
    IF( .NOT. ASSOCIATED( Element, PrevElement ) ) THEN
      ! One could use as well max or mean, for example
      ! Consistency is most important
      xmin = MINVAL( PotSelect % Values( PotSelect % Perm(Element % NodeIndexes ) ) )
      IF( xmin > 0.0 ) THEN
        PotP => PotB
      ELSE
        PotP => PotA
      END IF
    END IF
  END IF

  f = PotP % Values( PotP % Perm(n) )

END FUNCTION CoilPotential


! Returns the potential such that it is normalized to the desired current density.
!---------------------------------------------------------------------------------
FUNCTION CoilPotentialNormalized( Model, n, t ) RESULT(f)

  USE DefUtils

  IMPLICIT NONE

  TYPE(Model_t) :: Model
  INTEGER :: n
  REAL(KIND=dp) :: t,f

  LOGICAL :: Visited = .FALSE., Found, Stat
  TYPE( Variable_t), POINTER :: PotA, PotB, PotP, PotSelect => NULL()
  TYPE( Nodes_t) :: Nodes
  INTEGER :: i,j,m
  TYPE(Element_t), POINTER :: Element, PrevElement => NULL()
  REAL(KIND=dp) :: xmin, DesiredCurrentDensity, u, v, w, NormCoeff, detJ, gradPot(3)
  REAL(KIND=dp), ALLOCATABLE :: Basis(:), dBasisdx(:,:), NodalPot(:)
  TYPE(GaussIntegrationPoints_t) :: IP

  SAVE Visited, PotA, PotB, PotP, PotSelect, Nodes, &
      PrevElement, xmin, DesiredCurrentDensity, Basis, dBasisdx, NodalPot, &
      GradPot, NormCoeff

  IF( .NOT. Visited ) THEN

    PotB => VariableGet( Model % Mesh % Variables,'CoilPotB' )
    PotA => VariableGet( Model % Mesh % Variables,'CoilPot' )
    PotP => PotA
    PotSelect => VariableGet( Model % Mesh % Variables,'PotSelect' )

    DO i=1,Model % NumberOfSolvers
      DesiredCurrentDensity = ListGetCReal( Model % Solvers(i) % Values,&
          'Desired Current Density',Found )
      IF( Found ) EXIT
    END DO
    IF(.NOT. Found ) DesiredCurrentDensity = 1.0_dp

    n = Model % Solver % Mesh % MaxElementNodes
    ALLOCATE( Basis(n), dBasisdx(n,3), NodalPot(n), Nodes % x(n), Nodes % y(n), Nodes % z(n) )

    Visited = .TRUE.
  END IF

  Element => Model % CurrentElement

  IF( .NOT. ASSOCIATED( Element, PrevElement ) ) THEN
    m = GetElementNOFNodes()

    Nodes % x(1:m) = Model % Mesh % Nodes % x(Element % NodeIndexes)
    Nodes % y(1:m) = Model % Mesh % Nodes % y(Element % NodeIndexes)
    Nodes % z(1:m) = Model % Mesh % Nodes % z(Element % NodeIndexes)

    IP = GaussPoints( Element )
    u = SUM( IP % U ) / IP % n
    v = SUM( IP % V ) / IP % n
    w = SUM( IP % W ) / IP % n

    stat = ElementInfo( Element, Nodes, u, v, w, detJ, Basis, dBasisdx )

    IF( ASSOCIATED( PotSelect ) ) THEN
      ! One could use as well max or mean, for example
      ! Consistency is most important
      xmin = MINVAL( PotSelect % Values( PotSelect % Perm(Element % NodeIndexes ) ) )
      IF( xmin > 0.0_dp ) THEN
        PotP => PotB
      ELSE
        PotP => PotA
      END IF
    END IF

    NodalPot(1:m) = PotP % Values( PotP % Perm(Element % NodeIndexes) )

    DO i=1,3
      GradPot(i) = SUM( dBasisdx(1:m,i) * NodalPot(1:m) )
    END DO

    NormCoeff = DesiredCurrentDensity / SQRT( SUM(GradPot**2) )
    PrevElement => Element
  END IF

  f = NormCoeff * PotP % Values( PotP % Perm(n) )

END FUNCTION CoilPotentialNormalized


