--  Restarted primal-dual hybrid gradient (PDLP-style), as rust/prima-core/src/pdhg.rs has it
--  on the float64 kernels: diagonal scaling first, then projected PDHG steps with an adaptive
--  step size, step-size-weighted averages over each restart period, a check every
--  Evaluation_Frequency iterations for convergence, infeasibility (of the current iterate and
--  of the average) and whether to restart from the current point or the average, and a primal
--  weight rebalanced at each restart. Termination is judged on the original problem.
--
--  Not ported: warm starts, time limits and cancellation.

with Prima.Kkt; use Prima.Kkt;
with Prima.Problems; use Prima.Problems;
with Prima.Scaling; use Prima.Scaling;

package Prima.Pdhg with SPARK_Mode => On is

   Max_Iteration_Limit : constant := 2 ** 29;
   subtype Iteration_Count is Natural range 0 .. Max_Iteration_Limit;

   type Pdhg_Params is record
      Eps_Abs                      : Real := 1.0e-8;
      Eps_Rel                      : Real := 1.0e-8;
      Max_Iterations               : Iteration_Count := 100_000;
      Evaluation_Frequency         : Iteration_Count := 64;
      Scaling                      : Scaling_Params;
      Infeasibility_Tolerance      : Real := 1.0e-8;
      Restart_Sufficient_Reduction : Real := 0.2;
      Restart_Necessary_Reduction  : Real := 0.8;
      Restart_Artificial_Fraction  : Real := 0.36;
      Primal_Weight_Smoothing      : Real := 0.5;
   end record;

   --  What Scala's case class checks on construction.
   function Valid (Params : Pdhg_Params) return Boolean is
     (Params.Eps_Abs >= 0.0 and then Params.Eps_Rel >= 0.0
      and then Params.Max_Iterations > 0 and then Params.Evaluation_Frequency > 0
      and then Params.Primal_Weight_Smoothing in 0.0 .. 1.0
      and then Params.Restart_Sufficient_Reduction > 0.0
      and then Params.Restart_Sufficient_Reduction <= Params.Restart_Necessary_Reduction
      and then Params.Restart_Artificial_Fraction > 0.0
      and then Params.Restart_Artificial_Fraction <= 1.0
      and then Params.Infeasibility_Tolerance >= 0.0);

   type Solution (N, M : Count) is record
      Status               : Solve_Status := Numerical_Error;
      Primal               : Real_Array (1 .. N) := [others => 0.0];
      Dual                 : Real_Array (1 .. M) := [others => 0.0];
      Reduced_Costs        : Real_Array (1 .. N) := [others => 0.0];
      Objective_Value      : Real := 0.0;
      Dual_Objective_Value : Real := 0.0;
      Iterations           : Natural := 0;
      Restarts             : Natural := 0;
      Kkt                  : Kkt_Error;
      Final_Step_Size      : Real := 0.0;
      Final_Primal_Weight  : Real := 0.0;
   end record;

   --  Solve P from zero. Where Scala's arithmetic would leave the range of Real (see Prima),
   --  the status is Numerical_Error.
   procedure Solve (P : LP; Params : Pdhg_Params; S : out Solution)
     with Pre => Valid (P) and then Valid (Params) and then S.N = P.N and then S.M = P.M,
          Post => S.Iterations <= Params.Max_Iterations;

end Prima.Pdhg;
