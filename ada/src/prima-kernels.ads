--  The float64 vector operations PDHG runs on, as rust/prima-core/src/kernels.rs's F64Kernels
--  (Scala's ScalaKernels) has them: each loop in index order, each expression as written there.
--  Every result is checked to be a Real; Ok is cleared otherwise.

package Prima.Kernels with SPARK_Mode => On is

   function Same (A, B : Real_Array) return Boolean is
     (A'First = B'First and then A'Last = B'Last);

   --  Result := Alpha X + Beta Y.
   procedure Axpby
     (Alpha : Real; X : Real_Array; Beta : Real; Y : Real_Array; Result : out Real_Array;
      Ok : in out Boolean)
     with Pre => Same (X, Y) and then Result'First = X'First and then Result'Last = X'Last;

   --  Y := Alpha X + Beta Y.
   procedure Axpby_Into
     (Alpha : Real; X : Real_Array; Beta : Real; Y : in out Real_Array; Ok : in out Boolean)
     with Pre => Same (X, Y);

   --  Result := Alpha X.
   procedure Scale
     (Alpha : Real; X : Real_Array; Result : out Real_Array; Ok : in out Boolean)
     with Pre => Result'First = X'First and then Result'Last = X'Last;

   procedure Dot (X, Y : Real_Array; Result : out Real; Ok : in out Boolean)
     with Pre => Same (X, Y);

   procedure Squared_Norm (X : Real_Array; Result : out Real; Ok : in out Boolean)
     with Post => Result >= 0.0;

   --  Result := clamp (X - Tau (Cost - Kty), Lower, Upper).
   procedure Primal_Step
     (X, Kty, Cost : Real_Array; Lower, Upper : Ext_Array; Tau : Real;
      Result : out Real_Array; Ok : in out Boolean)
     with Pre => Same (X, Kty) and then Same (X, Cost)
       and then Result'First = X'First and then Result'Last = X'Last
       and then Lower'First = X'First and then Lower'Last = X'Last
       and then Upper'First = X'First and then Upper'Last = X'Last;

   --  Result := Y + Sigma (Rhs - Kx_Bar), projected onto the dual cone past the equalities.
   procedure Dual_Step
     (Y, Kx_Bar, Rhs : Real_Array; Sigma : Real; Num_Equalities : Count;
      Result : out Real_Array; Ok : in out Boolean)
     with Pre => Same (Y, Kx_Bar) and then Same (Y, Rhs)
       and then Result'First = Y'First and then Result'Last = Y'Last;

end Prima.Kernels;
