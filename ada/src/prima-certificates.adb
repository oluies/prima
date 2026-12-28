with Prima.Arith; use Prima.Arith;
with Prima.Reproducible;
with Prima.Sparse; use Prima.Sparse;

package body Prima.Certificates with SPARK_Mode => On is

   No_Violation : constant Violation := (Exists => False, Value => 0.0);

   function Square (V : Real) return Long_Float is (V * V)
     with Post => Square'Result in 0.0 .. 2.0 ** 1001;

   --  sum v*v over A, or not Ok if it leaves Real.
   procedure Squared_Norm (A : Real_Array; S : out Real; Ok : out Boolean)
     with Post => S >= 0.0
   is
   begin
      S := 0.0;
      Ok := True;
      for I in A'Range loop
         pragma Loop_Invariant (S >= 0.0);
         Add (S, Square (A (I)), Ok);
      end loop;
   end Squared_Norm;

   Gain_Over_Shortfall : constant := 100.0;
   Gain_Over_Rounding  : constant := 1.0E-13;
   --  Far above any tolerance in use.
   Refused             : constant := 0.1;

   --  Shortfall, or at least Refused if the direction gains too little. A gain g with shortfall
   --  s only proves that a solution is larger than about g / s, and a gain that rounding left of
   --  larger terms proves nothing. Gain is per unit of the direction and Scale the largest datum
   --  it is made of. Scala's Certificates has the reasoning.
   function Weighed (Shortfall : Real; Gain, Scale : Long_Float) return Real is
     (if Shortfall >= Refused
        or else Gain > Scale * (Gain_Over_Rounding + Gain_Over_Shortfall * Shortfall)
      then Shortfall
      else Refused)
     with Pre => Shortfall >= 0.0 and then Scale in 0.0 .. 2.0 ** 1001;

   --  hypot (sqrt (A) / Norm, sqrt (B) / Norm), the violation both certificates report, weighed
   --  against the value Gain, which is made of data no larger than Scale.
   function Combine (A, B : Real; Norm : Real; Gain : Real; Scale : Long_Float) return Violation
     with Pre => A >= 0.0 and then B >= 0.0 and then Norm >= Tiny
       and then Scale in 0.0 .. 2.0 ** 1001
   is
      SA : constant Long_Float := Reproducible.Sqrt (A);
      SB : constant Long_Float := Reproducible.Sqrt (B);
   begin
      if SA > Big or else SB > Big then
         return No_Violation;
      end if;
      declare
         QA : constant Long_Float := Quotient (SA, Norm);
         QB : constant Long_Float := Quotient (SB, Norm);
      begin
         if abs QA > Big or else abs QB > Big then
            return No_Violation;
         end if;
         declare
            R : constant Long_Float := Reproducible.Hypot (QA, QB);
         begin
            if R > Big then
               return No_Violation;
            end if;
            return (Exists => True, Value => Weighed (R, Quotient (Gain, Norm), Scale));
         end;
      end;
   end Combine;

   --  Reduced / Norm_J as the certificates scale a column or row violation: an empty column or
   --  row has nothing to scale. (Every norm here is finite.)
   procedure Scaled
     (Reduced : Real; Norm_J : Real; Result : out Real; Ok : in out Boolean)
     with Pre => Norm_J >= 0.0
   is
   begin
      Result := 0.0;
      if Norm_J > 0.0 then
         if Norm_J >= Tiny then
            Store (Result, Quotient (Reduced, Norm_J), Ok);
         else
            Ok := False;
         end if;
      end if;
   end Scaled;

   function Primal_Infeasibility (P : LP; Y, Aty : Real_Array) return Violation is
      M : constant Count := P.M;
      N : constant Count := P.N;
      Norm_Sq : Real;
      Value, Residual_Sq, Cone_Sq : Real := 0.0;
      Ok : Boolean;
      Column_Norm : Real_Array (1 .. N);
      Scale : Long_Float := 0.0;
   begin
      Squared_Norm (Y, Norm_Sq, Ok);
      if not Ok or else Norm_Sq <= 0.0 then
         return No_Violation;
      end if;
      declare
         Norm : constant Long_Float := Reproducible.Sqrt (Norm_Sq);
      begin
         if Norm < Tiny then
            return No_Violation;
         end if;
         for I in 1 .. M loop
            pragma Loop_Invariant (Scale in 0.0 .. 2.0 ** 1001);
            Add (Value, P.Rhs (I) * Y (I), Ok);
            if Y (I) /= 0.0 then
               Scale := Long_Float'Max (Scale, abs P.Rhs (I));
            end if;
         end loop;
         Column_Norms (P.A, Column_Norm, Ok);
         for I in 1 .. N loop
            pragma Loop_Invariant (Residual_Sq >= 0.0);
            pragma Loop_Invariant (Scale in 0.0 .. 2.0 ** 1001);
            declare
               Reduced : constant Real := -Aty (I);
               S : Real;
            begin
               if Reduced > 0.0 then
                  if P.Lower (I).Kind = Neg_Inf then
                     Scaled (Reduced, Column_Norm (I), S, Ok);
                     Add (Residual_Sq, Square (S), Ok);
                  else
                     Add (Value, P.Lower (I).V * Reduced, Ok);
                     if P.Lower (I).V /= 0.0 then
                        Scale := Long_Float'Max
                          (Scale, abs Product (P.Lower (I).V, Column_Norm (I)));
                     end if;
                  end if;
               elsif Reduced < 0.0 then
                  if P.Upper (I).Kind = Pos_Inf then
                     Scaled (Reduced, Column_Norm (I), S, Ok);
                     Add (Residual_Sq, Square (S), Ok);
                  else
                     Add (Value, P.Upper (I).V * Reduced, Ok);
                     if P.Upper (I).V /= 0.0 then
                        Scale := Long_Float'Max
                          (Scale, abs Product (P.Upper (I).V, Column_Norm (I)));
                     end if;
                  end if;
               end if;
            end;
         end loop;
         for I in P.Num_Eq + 1 .. M loop
            pragma Loop_Invariant (Cone_Sq >= 0.0);
            if Y (I) < 0.0 then
               Add (Cone_Sq, Square (Y (I)), Ok);
            end if;
         end loop;
         if not Ok or else not (Value > 0.0) then
            return No_Violation;
         end if;
         return Combine (Residual_Sq, Cone_Sq, Norm, Value, Scale);
      end;
   end Primal_Infeasibility;

   function Dual_Infeasibility (P : LP; D, Kd : Real_Array) return Violation is
      M : constant Count := P.M;
      N : constant Count := P.N;
      Norm_Sq : Real;
      Value, Row_Sq, Bound_Sq : Real := 0.0;
      Ok : Boolean;
      Row_Norm : Real_Array (1 .. M);
      Scale : Long_Float := 0.0;
   begin
      Squared_Norm (D, Norm_Sq, Ok);
      if not Ok or else Norm_Sq <= 0.0 then
         return No_Violation;
      end if;
      declare
         Norm : constant Long_Float := Reproducible.Sqrt (Norm_Sq);
      begin
         if Norm < Tiny then
            return No_Violation;
         end if;
         for I in 1 .. N loop
            pragma Loop_Invariant (Scale in 0.0 .. 2.0 ** 1001);
            Add (Value, P.Objective (I) * D (I), Ok);
            if D (I) /= 0.0 then
               Scale := Long_Float'Max (Scale, abs P.Objective (I));
            end if;
         end loop;
         if not Ok or else not (Value < 0.0) then
            return No_Violation;
         end if;
         Row_Norms (P.A, Row_Norm, Ok);
         for I in 1 .. M loop
            pragma Loop_Invariant (Row_Sq >= 0.0);
            declare
               V : constant Real := Kd (I);
               S : Real := 0.0;
            begin
               if I <= P.Num_Eq or else V < 0.0 then
                  --  A violation that is exactly zero needs no norm.
                  if V /= 0.0 then
                     Scaled (V, Row_Norm (I), S, Ok);
                  end if;
                  Add (Row_Sq, Square (S), Ok);
               end if;
            end;
         end loop;
         for I in 1 .. N loop
            pragma Loop_Invariant (Bound_Sq >= 0.0);
            declare
               Di : constant Real := D (I);
            begin
               if (Di > 0.0 and then P.Upper (I).Kind /= Pos_Inf)
                 or else (Di < 0.0 and then P.Lower (I).Kind /= Neg_Inf)
               then
                  Add (Bound_Sq, Square (Di), Ok);
               end if;
            end;
         end loop;
         if not Ok then
            return No_Violation;
         end if;
         return Combine (Row_Sq, Bound_Sq, Norm, -Value, Scale);
      end;
   end Dual_Infeasibility;

   function Classify
     (P : LP; X, Y : Real_Array; Tolerance : Real; Kx, Kty : Real_Array) return Classification
   is
      PI : constant Violation := Primal_Infeasibility (P, Y, Kty);
   begin
      if PI.Exists and then PI.Value <= Tolerance then
         return Primal_Infeasible;
      end if;
      declare
         DI : constant Violation := Dual_Infeasibility (P, X, Kx);
      begin
         if DI.Exists and then DI.Value <= Tolerance then
            return Dual_Infeasible;
         end if;
      end;
      return None;
   end Classify;

end Prima.Certificates;
