--  solve_bench FILE.json ROUNDS: times the solve for bench/run.py, as bench/rust does.
with Ada.Command_Line;
with Ada.Real_Time; use Ada.Real_Time;
with Ada.Strings.Unbounded;
with Ada.Text_IO; use Ada.Text_IO;
with GNATCOLL.JSON; use GNATCOLL.JSON;
with Prima; use Prima;
with Prima.Pdhg; use Prima.Pdhg;
with Prima.Bits;
with Prima.Problems; use Prima.Problems;

procedure Solve_Bench is
   subtype JV is JSON_Value;
   function F (V : JV; Key : String) return JV is (Get (V, Key));
   function Item (V : JV; I : Positive) return JV is (Get (JSON_Array'(Get (V)), I));
   function Len (V : JV) return Natural is (Length (JSON_Array'(Get (V))));
   function Num (V : JV) return Long_Float is
     (case Kind (V) is
         when JSON_Float_Type => Get_Long_Float (V),
         when JSON_Int_Type   => Long_Float (Long_Long_Integer'(Get (V))),
         when others          => raise Constraint_Error with "not a number");
   function Nat (V : JV) return Natural is (Natural (Long_Integer'(Get (V))));
   function Floats (V : JV) return Real_Array is
   begin
      return A : Real_Array (1 .. Len (V)) do
         for I in 1 .. Len (V) loop
            A (I) := Num (Item (V, I));
         end loop;
      end return;
   end Floats;
   function Bounds (V : JV; Null_As : Ext) return Ext_Array is
   begin
      return A : Ext_Array (1 .. Len (V)) do
         for I in 1 .. Len (V) loop
            if Kind (Item (V, I)) = JSON_Null_Type then
               A (I) := Null_As;
            else
               A (I) := Fin (Num (Item (V, I)));
            end if;
         end loop;
      end return;
   end Bounds;
   function Load (D : JV) return LP is
      Rows : constant Natural := Nat (F (D, "rows"));
      Cols : constant Natural := Nat (F (D, "cols"));
      Vals : constant JV := F (D, "values");
      Nnz  : constant Natural := Len (Vals);
   begin
      return P : LP (Cols, Rows, Nnz) do
         P.Objective := Floats (F (D, "objective"));
         P.Offset := Num (F (D, "objective_offset"));
         P.Rhs := Floats (F (D, "rhs"));
         P.Num_Eq := Nat (F (D, "num_equalities"));
         P.Lower := Bounds (F (D, "lower"), Minus_Infinity);
         P.Upper := Bounds (F (D, "upper"), Plus_Infinity);
         for R in 0 .. Rows loop
            P.A.Row_Ptr (R) := Nat (Item (F (D, "row_ptr"), R + 1));
         end loop;
         for K in 1 .. Nnz loop
            P.A.Col_Idx (K) := Nat (Item (F (D, "col_indices"), K)) + 1;
         end loop;
         P.A.Values := Floats (Vals);
      end return;
   end Load;

   use Ada.Strings.Unbounded;
   Text : Unbounded_String;
   File : File_Type;
begin
   Open (File, In_File, Ada.Command_Line.Argument (1));
   while not End_Of_File (File) loop
      Append (Text, Get_Line (File));
   end loop;
   Close (File);
   declare
      P : constant LP := Load (Read (To_String (Text)));
      Params : constant Pdhg_Params := (Max_Iterations => 30_000, others => <>);
      S : Solution (P.N, P.M);
      Start : Time;
      Took : Time_Span;
   begin
      if not Valid (P) then
         raise Constraint_Error with "not a problem this port can hold";
      end if;
      for Round in 1 .. Positive'Value (Ada.Command_Line.Argument (2)) loop
         Start := Clock;
         Solve (P, Params, S);
         Took := Clock - Start;
         Put_Line ((if S.Status = Iteration_Limit then "IterationLimit" else S.Status'Image)
                   & S.Iterations'Image & S.Restarts'Image
                   & Prima.Bits.To_Bits (S.Objective_Value)'Image
                   & Natural'Image (Took / Milliseconds (1)));
      end loop;
   end;
end Solve_Bench;
