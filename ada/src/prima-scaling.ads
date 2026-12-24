--  Diagonal rescaling before PDHG: Ruiz equilibration, then one Pock-Chambolle step, as
--  rust/prima-core/src/scaling.rs does.
--
--  The scaled problem is min (Dc c) . x~ subject to (Dr A Dc) x~ (= or >=) Dr q and
--  l / Dc <= x~ <= u / Dc, with x = Dc x~ and y = Dr y~.

with Prima.Problems; use Prima.Problems;

package Prima.Scaling with SPARK_Mode => On is

   type Scaling_Params is record
      Ruiz_Iterations      : Natural := 10;
      Apply_Pock_Chambolle : Boolean := True;
      Pock_Chambolle_Alpha : Real := 1.0;
   end record;

   subtype Factor is Real range Tiny .. Big;
   type Factor_Array is array (Pos range <>) of Factor;

   type Scaled (N, M, Nnz : Count) is record
      P         : LP (N, M, Nnz);
      Row_Scale : Factor_Array (1 .. M);
      Col_Scale : Factor_Array (1 .. N);
      Ok        : Boolean;
   end record;

   --  Ok is False if a factor or a scaled value would leave the range of Real.
   procedure Scale (P : LP; Params : Scaling_Params; S : out Scaled)
     with Pre => Valid (P) and then S.N = P.N and then S.M = P.M and then S.Nnz = P.Nnz,
          Post => (if S.Ok then Valid (S.P));

end Prima.Scaling;
