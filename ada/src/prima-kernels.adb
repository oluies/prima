with Prima.Arith; use Prima.Arith;

package body Prima.Kernels with SPARK_Mode => On is

   procedure Axpby
     (Alpha : Real; X : Real_Array; Beta : Real; Y : Real_Array; Result : out Real_Array;
      Ok : in out Boolean)
   is
   begin
      Result := [others => 0.0];
      for I in Result'Range loop
         Store (Result (I), Alpha * X (I) + Beta * Y (I), Ok);
      end loop;
   end Axpby;

   procedure Axpby_Into
     (Alpha : Real; X : Real_Array; Beta : Real; Y : in out Real_Array; Ok : in out Boolean)
   is
   begin
      for I in Y'Range loop
         Store (Y (I), Alpha * X (I) + Beta * Y (I), Ok);
      end loop;
   end Axpby_Into;

   procedure Scale
     (Alpha : Real; X : Real_Array; Result : out Real_Array; Ok : in out Boolean)
   is
   begin
      Result := [others => 0.0];
      for I in Result'Range loop
         Store (Result (I), Alpha * X (I), Ok);
      end loop;
   end Scale;

   procedure Dot (X, Y : Real_Array; Result : out Real; Ok : in out Boolean) is
   begin
      Result := 0.0;
      for I in X'Range loop
         Add (Result, X (I) * Y (I), Ok);
      end loop;
   end Dot;

   procedure Squared_Norm (X : Real_Array; Result : out Real; Ok : in out Boolean) is
   begin
      Result := 0.0;
      for I in X'Range loop
         pragma Loop_Invariant (Result >= 0.0);
         Add (Result, X (I) * X (I), Ok);
      end loop;
   end Squared_Norm;

   procedure Primal_Step
     (X, Kty, Cost : Real_Array; Lower, Upper : Ext_Array; Tau : Real;
      Result : out Real_Array; Ok : in out Boolean)
   is
   begin
      Result := [others => 0.0];
      for I in Result'Range loop
         declare
            Step : constant Long_Float := X (I) - Tau * (Cost (I) - Kty (I));
         begin
            --  The comparisons in the Scala order. A bound absent is no constraint.
            if Lower (I).Kind = Finite and then Step < Lower (I).V then
               Result (I) := Lower (I).V;
            elsif Upper (I).Kind = Finite and then Step > Upper (I).V then
               Result (I) := Upper (I).V;
            else
               Store (Result (I), Step, Ok);
            end if;
         end;
      end loop;
   end Primal_Step;

   procedure Dual_Step
     (Y, Kx_Bar, Rhs : Real_Array; Sigma : Real; Num_Equalities : Count;
      Result : out Real_Array; Ok : in out Boolean)
   is
   begin
      Result := [others => 0.0];
      for I in Result'Range loop
         declare
            Step : constant Long_Float := Y (I) + Sigma * (Rhs (I) - Kx_Bar (I));
         begin
            if I - Result'First < Num_Equalities or else Step > 0.0 then
               Store (Result (I), Step, Ok);
            else
               Result (I) := 0.0;
            end if;
         end;
      end loop;
   end Dual_Step;

end Prima.Kernels;
