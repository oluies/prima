with Prima.Arith; use Prima.Arith;

package body Prima.Problems with SPARK_Mode => On is

   procedure Primal_Objective (P : LP; X : Real_Array; Result : out Real; Ok : out Boolean) is
   begin
      Result := P.Offset;
      Ok := True;
      for J in 1 .. P.N loop
         Add (Result, P.Objective (J) * X (J), Ok);
      end loop;
   end Primal_Objective;

end Prima.Problems;
