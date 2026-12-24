with Prima.Arith; use Prima.Arith;
with Prima.Reproducible;
with Prima.Sparse; use Prima.Sparse;

package body Prima.Scaling with SPARK_Mode => On is

   --  1 / sqrt (Norm), or 1 for an empty row or column.
   procedure Inverse_Root (Norm : Real; F : out Real; Ok : in out Boolean)
     with Post => F >= 0.0
   is
   begin
      F := 1.0;
      if Norm > 0.0 then
         declare
            Root : constant Long_Float := Reproducible.Sqrt (Norm);
         begin
            if Root >= Tiny then
               Store (F, Quotient (1.0, Root), Ok);
            else
               Ok := False;
            end if;
         end;
      end if;
   end Inverse_Root;

   --  Cumulative := Cumulative * Factor, entry by entry.
   procedure Accumulate
     (Cumulative : in out Factor_Array; F : Real_Array; Ok : in out Boolean)
     with Pre => F'First = Cumulative'First and then F'Last = Cumulative'Last
   is
   begin
      for I in Cumulative'Range loop
         declare
            V : constant Long_Float := Product (Cumulative (I), F (I));
         begin
            if V in Tiny .. Big then
               Cumulative (I) := V;
            else
               Ok := False;
            end if;
         end;
      end loop;
   end Accumulate;

   --  l / Dc and u / Dc; an infinite bound stays as it is.
   procedure Scale_Box
     (Lower, Upper : in out Ext_Array; Col_Scale : Factor_Array; Ok : in out Boolean)
     with Pre => Valid_Box (Lower, Upper) and then Col_Scale'First = Lower'First
       and then Col_Scale'Last = Lower'Last,
     Post => Valid_Box (Lower, Upper)
   is
   begin
      for I in Lower'Range loop
         pragma Loop_Invariant (Valid_Box (Lower, Upper));
         if Lower (I).Kind = Finite then
            declare
               V : Real := 0.0;
            begin
               Store (V, Quotient (Lower (I).V, Col_Scale (I)), Ok);
               Lower (I) := Fin (V);
            end;
         end if;
         if Upper (I).Kind = Finite then
            declare
               V : Real := 0.0;
            begin
               Store (V, Quotient (Upper (I).V, Col_Scale (I)), Ok);
               Upper (I) := Fin (V);
            end;
         end if;
      end loop;
   end Scale_Box;

   procedure Scale (P : LP; Params : Scaling_Params; S : out Scaled) is
      M : constant Count := P.M;
      N : constant Count := P.N;
      Row_Scale : Factor_Array (1 .. M) := [others => 1.0];
      Col_Scale : Factor_Array (1 .. N) := [others => 1.0];
      A : Matrix := P.A;
      Row_Factor : Real_Array (1 .. M);
      Col_Factor : Real_Array (1 .. N) := [others => 0.0];
      Ok : Boolean := True;
      Step_Ok : Boolean;
   begin
      for Iteration in 1 .. Params.Ruiz_Iterations loop
         pragma Loop_Invariant (Valid (A) and then A.Rows = M and then A.Cols = N);
         exit when not Ok;
         for R in 1 .. M loop
            Inverse_Root (Row_Max_Abs (A, R), Row_Factor (R), Ok);
         end loop;
         declare
            T : constant Matrix := Transpose (A);
         begin
            if Valid (T) then
               for C in 1 .. N loop
                  Inverse_Root (Row_Max_Abs (T, C), Col_Factor (C), Ok);
               end loop;
            else
               Ok := False;
            end if;
         end;
         Scale_By (A, Row_Factor, Col_Factor, Step_Ok);
         Ok := Ok and then Step_Ok;
         Accumulate (Row_Scale, Row_Factor, Ok);
         Accumulate (Col_Scale, Col_Factor, Ok);
      end loop;

      if Params.Apply_Pock_Chambolle and then Ok then
         declare
            Alpha : constant Real := Params.Pock_Chambolle_Alpha;
            Sum   : Real;
         begin
            if abs Alpha <= 4.0 then
               for R in 1 .. M loop
                  Row_Abs_Pow_Sum (A, R, 2.0 - Alpha, Sum, Step_Ok);
                  Ok := Ok and then Step_Ok;
                  Inverse_Root (Sum, Row_Factor (R), Ok);
               end loop;
               declare
                  T : constant Matrix := Transpose (A);
               begin
                  if Valid (T) then
                     for C in 1 .. N loop
                        Row_Abs_Pow_Sum (T, C, Alpha, Sum, Step_Ok);
                        Ok := Ok and then Step_Ok;
                        Inverse_Root (Sum, Col_Factor (C), Ok);
                     end loop;
                  else
                     Ok := False;
                  end if;
               end;
               Scale_By (A, Row_Factor, Col_Factor, Step_Ok);
               Ok := Ok and then Step_Ok;
               Accumulate (Row_Scale, Row_Factor, Ok);
               Accumulate (Col_Scale, Col_Factor, Ok);
            else
               Ok := False;
            end if;
         end;
      end if;

      --  Apply the factors. They are positive, so infinite bounds keep their sign.
      S.P.Offset := P.Offset;
      S.P.Num_Eq := P.Num_Eq;
      S.P.Objective := [others => 0.0];
      S.P.Rhs := [others => 0.0];
      S.P.Lower := P.Lower;
      S.P.Upper := P.Upper;
      for R in 1 .. M loop
         Store (S.P.Rhs (R), Product (P.Rhs (R), Row_Scale (R)), Ok);
      end loop;
      for I in 1 .. N loop
         Store (S.P.Objective (I), Product (P.Objective (I), Col_Scale (I)), Ok);
      end loop;
      Scale_Box (S.P.Lower, S.P.Upper, Col_Scale, Ok);
      S.Row_Scale := Row_Scale;
      S.Col_Scale := Col_Scale;
      S.Ok := Ok;
      S.P.A := A;
   end Scale;

end Prima.Scaling;
