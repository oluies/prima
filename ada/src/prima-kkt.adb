with Prima.Arith; use Prima.Arith;
with Prima.Reproducible;
with Prima.Sparse; use Prima.Sparse;

package body Prima.Kkt with SPARK_Mode => On is

   function Square (V : Real) return Long_Float is (V * V)
     with Post => Square'Result in 0.0 .. 2.0 ** 1001;

   procedure Weighted
     (E : Kkt_Error; Primal_Weight : Real; Result : out Real; Ok : out Boolean)
   is
      Gap : constant Long_Float := E.Primal_Objective - E.Dual_Objective;
      Sum : Real := 0.0;
   begin
      Result := 0.0;
      Ok := True;
      if abs Gap > Big then
         Ok := False;
         return;
      end if;
      declare
         G : constant Real := Gap;
         --  (w * r_p * r_p + r_d * r_d / w) + gap * gap, in the Scala order, each partial
         --  result checked.
         WP  : Real := 0.0;
         WPP : Real := 0.0;
         DD  : Real := 0.0;
         DDW : Real := 0.0;
      begin
         Store (WP, Product (Primal_Weight, E.Primal_Residual_Norm), Ok);
         Store (WPP, Product (WP, E.Primal_Residual_Norm), Ok);
         Store (DD, Square (E.Dual_Residual_Norm), Ok);
         Store (DDW, Quotient (DD, Primal_Weight), Ok);
         Store (Sum, WPP + DDW, Ok);
         Add (Sum, Square (G), Ok);
         if Ok and then Sum >= 0.0 then
            Store (Result, Reproducible.Sqrt (Sum), Ok);
         else
            Ok := False;
         end if;
      end;
   end Weighted;

   function Converged
     (E : Kkt_Error; Rhs_Norm, Objective_Norm, Eps_Abs, Eps_Rel : Real) return Boolean
   is
      Primal_Tolerance : constant Long_Float := Eps_Abs + Eps_Rel * Rhs_Norm;
      Dual_Tolerance   : constant Long_Float := Eps_Abs + Eps_Rel * Objective_Norm;
      Gap_Tolerance    : constant Long_Float :=
        Eps_Abs + Eps_Rel * (abs E.Primal_Objective + abs E.Dual_Objective);
      Gap : constant Long_Float := E.Primal_Objective - E.Dual_Objective;
   begin
      return E.Primal_Residual_Norm <= Primal_Tolerance
        and then E.Dual_Residual_Norm <= Dual_Tolerance
        and then abs Gap <= Gap_Tolerance;
   end Converged;

   procedure Norm2 (A : Real_Array; Result : out Real; Ok : out Boolean) is
      S : Real := 0.0;
   begin
      Ok := True;
      for I in A'Range loop
         pragma Loop_Invariant (S >= 0.0);
         Add (S, Square (A (I)), Ok);
      end loop;
      Result := 0.0;
      Store (Result, Reproducible.Sqrt (S), Ok);
   end Norm2;

   --  Equalities must hold exactly; >= rows contribute only their shortfall.
   procedure Primal_Residual_Squared
     (P : LP; Ax : Real_Array; Result : out Real; Ok : in out Boolean)
     with Pre => Ax'First = 1 and then Ax'Last = P.M, Post => Result >= 0.0
   is
   begin
      Result := 0.0;
      for I in 1 .. P.M loop
         pragma Loop_Invariant (Result >= 0.0);
         declare
            R : constant Long_Float :=
              (if I <= P.Num_Eq then Ax (I) - P.Rhs (I)
               else Reproducible.Max (P.Rhs (I) - Ax (I), 0.0));
         begin
            if abs R <= Big then
               Add (Result, Square (R), Ok);
            else
               Ok := False;
            end if;
         end;
      end loop;
   end Primal_Residual_Squared;

   procedure Evaluate_With
     (P : LP; X, Y, Ax, Aty : Real_Array; E : out Kkt_Error; Ok : out Boolean)
   is
      Primal_Sq, Primal_Obj : Real;
      Dual_Obj : Real := P.Offset;
      Dual_Sq  : Real := 0.0;
      Step_Ok : Boolean;
   begin
      E := (others => 0.0);
      Ok := True;
      Primal_Residual_Squared (P, Ax, Primal_Sq, Ok);
      Primal_Objective (P, X, Primal_Obj, Step_Ok);
      Ok := Ok and then Step_Ok;

      for I in 1 .. P.M loop
         Add (Dual_Obj, P.Rhs (I) * Y (I), Ok);
      end loop;
      for I in 1 .. P.N loop
         pragma Loop_Invariant (Dual_Sq >= 0.0);
         declare
            Reduced : constant Long_Float := P.Objective (I) - Aty (I);
         begin
            if abs Reduced > Big then
               Ok := False;
            elsif Reduced > 0.0 then
               if P.Lower (I).Kind = Neg_Inf then
                  Add (Dual_Sq, Square (Reduced), Ok);
               else
                  Add (Dual_Obj, P.Lower (I).V * Reduced, Ok);
               end if;
            elsif Reduced < 0.0 then
               if P.Upper (I).Kind = Pos_Inf then
                  Add (Dual_Sq, Square (Reduced), Ok);
               else
                  Add (Dual_Obj, P.Upper (I).V * Reduced, Ok);
               end if;
            end if;
         end;
      end loop;

      E.Primal_Objective := Primal_Obj;
      E.Dual_Objective := Dual_Obj;
      Store (E.Primal_Residual_Norm, Reproducible.Sqrt (Primal_Sq), Ok);
      Store (E.Dual_Residual_Norm, Reproducible.Sqrt (Dual_Sq), Ok);
   end Evaluate_With;

   procedure Evaluate (P : LP; X, Y : Real_Array; E : out Kkt_Error; Ok : out Boolean) is
      Ax  : Real_Array (1 .. P.M);
      Aty : Real_Array (1 .. P.N);
      T   : constant Matrix := Transpose (P.A);
      Ok1, Ok2 : Boolean;
   begin
      E := (others => 0.0);
      Multiply (P.A, X, Ax, Ok1);
      if not Valid (T) then
         Ok := False;
         return;
      end if;
      Multiply (T, Y, Aty, Ok2);
      Evaluate_With (P, X, Y, Ax, Aty, E, Ok);
      Ok := Ok and then Ok1 and then Ok2;
   end Evaluate;

end Prima.Kkt;
