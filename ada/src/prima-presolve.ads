--  Presolve and postsolve with duals, as rust/prima-core/src/presolve.rs has them.
--
--  Four exact reductions, applied in passes until nothing changes: a column whose bounds
--  coincide is fixed; a row with no live entries either holds outright or proves the problem
--  infeasible; a row with one live entry becomes a bound on that column; a column in no live row
--  is set by its cost alone. Each is logged so Restore can map a solution of the reduced
--  problem back to the original, duals included, undoing them newest first.
--
--  Unlike the Rust PresolveResult, the result does not hold a copy of the original problem:
--  Restore and Solve take it as a parameter, and require the one Presolve was given.

with Prima.Pdhg; use Prima.Pdhg;
with Prima.Problems; use Prima.Problems;

package Prima.Presolve with SPARK_Mode => On is

   type Undo_Kind is (Fixed_Column, Empty_Column, Empty_Row, Singleton_Row);

   type Undo is record
      Kind         : Undo_Kind := Empty_Row;
      Index        : Pos := 1;
      Column       : Pos := 1;
      Value        : Real := 0.0;
      Reduced_Cost : Real := 0.0;
      Coefficient  : Real := 0.0;
      Bound        : Real := 0.0;
   end record;
   --  One entry per column and per row at most.
   subtype Undo_Index is Positive range 1 .. 2 * Max_Size;
   type Undo_Array is array (Undo_Index range <>) of Undo;

   type Stats is record
      Fixed_Columns  : Count := 0;
      Empty_Columns  : Count := 0;
      Empty_Rows     : Count := 0;
      Singleton_Rows : Count := 0;
   end record;

   subtype Undo_Count is Natural range 0 .. 2 * Max_Size;

   --  N, M: the original's shape; RN, RM, RNnz: the reduced problem's; U: the undo log's length.
   type Presolve_Result (N, M, RN, RM, RNnz : Count; U : Undo_Count) is record
      Reduced               : LP (RN, RM, RNnz);
      Statistics            : Stats;
      Log                   : Undo_Array (1 .. U);
      Column_Map            : Pos_Array (1 .. RN);
      Row_Map               : Pos_Array (1 .. RM);
      Proven_Infeasible     : Boolean := False;
      Unbounded_If_Feasible : Boolean := False;
      --  False if presolve met a value beyond Real; nothing else in the result then holds.
      Ok                    : Boolean := True;
   end record;

   --  The structure Restore relies on: maps and log entries that index the original.
   function Valid (R : Presolve_Result) return Boolean is
     (Valid (R.Reduced) and then R.RN <= R.N and then R.RM <= R.M
      and then (for all J in 1 .. R.RN => R.Column_Map (J) <= R.N)
      and then (for all I in 1 .. R.RM => R.Row_Map (I) <= R.M)
      and then (for all K in 1 .. R.U =>
                  R.Log (K).Index <= (if R.Log (K).Kind in Fixed_Column | Empty_Column
                                      then R.N else R.M)
                  and then R.Log (K).Column <= R.N));

   --  Reduce P as far as the exact rules allow, in at most Max_Passes passes (20 is Scala's
   --  default).
   function Presolve (P : LP; Max_Passes : Natural := 20) return Presolve_Result
     with Pre => Valid (P),
          Post => Presolve'Result.N = P.N and then Presolve'Result.M = P.M;

   --  Map a solution of the reduced problem back onto the original P, duals included.
   procedure Restore
     (P : LP; R : Presolve_Result; Reduced : Solution; S : out Solution)
     with Pre => Valid (P) and then R.N = P.N and then R.M = P.M and then Valid (R)
       and then R.Ok and then not R.Proven_Infeasible
       and then Reduced.N = R.RN and then Reduced.M = R.RM
       and then S.N = P.N and then S.M = P.M,
     Post => S.Iterations = Reduced.Iterations;

   --  Solve the reduced problem and map the answer back, falling back to the original P when
   --  the reduced solve ends at its iteration limit, as Scala's PresolveResult.solve (#27). The
   --  iterations reported are the sum of both solves.
   procedure Solve
     (P : LP; R : Presolve_Result; Params : Pdhg_Params; S : out Solution)
     with Pre => Valid (P) and then Valid (Params) and then R.N = P.N and then R.M = P.M
       and then Valid (R) and then R.Ok and then not R.Proven_Infeasible
       and then S.N = P.N and then S.M = P.M;

end Prima.Presolve;
