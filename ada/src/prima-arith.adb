package body Prima.Arith with SPARK_Mode => On is

   procedure Add (S : in out Real; T : Long_Float; Ok : in out Boolean) is
      R : constant Long_Float := S + T;
   begin
      if abs R <= Big then
         S := R;
      else
         Ok := False;
      end if;
   end Add;

   procedure Store (Target : in out Real; X : Long_Float; Ok : in out Boolean) is
   begin
      if abs X <= Big then
         Target := X;
      else
         Ok := False;
      end if;
   end Store;

end Prima.Arith;
