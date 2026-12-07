! DEV-1708: the model of the closed stranded coil check cases. Ring 1 of the
! rings of circuits_harmonic_closed_series_sense (r 1.25..1.5 cm, 0.25 cm high)
! is a 10-turn closed stranded coil along the CoilSolver's current, normalized
! as TRAFOLO writes it: unit current density ("Normalize Coil Current" with no
! desired current, "Fix Input Current Density") and "Electrode Area" the
! cross-section, 6.25e-6 m^2. Ring 2 is air. Each case file adds the Header,
! Simulation and Component 1 sections.
Constants 1
   Permittivity of Vacuum = 8.8542e-12
End
Initial Condition 1
   A re {e} = Real 0
   A im {e} = Real 0
End
Solver 1  !---- CoilSolver, CoilSolver
   Exec Solver = Before All
   Equation = "CoilSolver"
   Procedure = "CoilSolver" "CoilSolver"
   Steady State Convergence Tolerance = 1e-06
   Nonlinear System Consistent Norm = Logical True
   Linear System Solver = "Iterative"
   Linear System Preconditioning = ILU2
   Linear System Max Iterations = 5000
   Linear System Convergence Tolerance = 1e-10
   Linear System Iterative Method = BiCGStab
   Linear System Abort Not Converged = True
   Linear System Residual Output = 1000
   Normalize Coil Current = Logical True
   Fix Input Current Density = Logical True
   Coil Closed = Logical True
   Narrow Interface = Logical True
   Calculate Elemental Fields = Logical True
   Coil Conductivity Fix = Logical True
End
Solver 2  !---- CircuitsAndDynamics, CircuitsAndDynamicsHarmonic
   Exec Solver = Always
   Equation = Circuits
   Variable = X
   No Matrix = Logical True
   Procedure = "CircuitsAndDynamics" "CircuitsAndDynamicsHarmonic"
End
Solver 3  !---- MagnetoDynamics, WhitneyAVHarmonicSolver
   Exec Solver = Always
   Equation = "MGDynamics"
   Variable = "A[A re:1 A im:1]"
   Procedure = "MagnetoDynamics" "WhitneyAVHarmonicSolver"
   Angular Frequency = 314.159265359
   Export Lagrange Multiplier = Logical True
   Linear System Symmetric = Logical True
   Linear System Complex = Logical True
   Linear System Solver = Iterative
   Linear System Iterative Method = BicgstabL
   Linear System preconditioning = Circuit
   Linear System Convergence Tolerance = 1.e-10
   Linear System Max Iterations = 5000
   Linear System Residual Output = 1000
   BicgStabL Polynomial Degree = 4
   Steady State Convergence Tolerance = 1e-08
End
Solver 4  !---- CircuitsAndDynamics, CircuitsOutput
   Exec Solver = Always
   Equation = Circuits Output
   Procedure = "CircuitsAndDynamics" "CircuitsOutput"
End
Equation 1
   Active Solvers(1) = 3
End
Equation 2
   Active Solvers(4) = 1 2 3 4
End
Material 1  !---- air
   Name = air
   Electric Conductivity = 0
   Relative Permeability = 1
End
Material 2  !---- copper
   Name = copper
   Relative Permeability = 1
   Electric Conductivity = 58e6
End
Body 1  !---- air
   Name = air
   Target Bodies(1) = 1
   Equation = 1
   Material = 1
   Initial Condition = 1
End
Body 2  !---- ring 1, closed stranded
   Name = ring1
   Target Bodies(1) = 2
   Equation = 2
   Material = 2
   Initial Condition = 1
   Body Force = 1
End
Body 3  !---- ring 2 as air
   Name = ring2air
   Target Bodies(1) = 3
   Equation = 1
   Material = 1
   Initial Condition = 1
End
Body Force 1  !---- Circuit
   Name = "Circuit"
   S1 Re = Real 1
   S1 Im = Real 0
End
Boundary Condition 1  !---- outer
   Name = outer
   Target Boundaries(3) = 1 2 3
   A re {e} = Real 0
   A im {e} = Real 0
End
