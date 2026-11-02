#include "gtest/gtest.h"

#include "ROOT/TestSupport.hxx"

#include "TInterpreter.h"
#include "TSystem.h"

#include <fstream>
#include <string>

// Recompiling a script whose shared library is already loaded in the session
// is not supported (https://github.com/root-project/root/issues/7199): a
// modified script is reported with an error and the loaded version stays in
// use, forcing the recompilation of an unmodified script is skipped.
TEST(TSystemCompileMacro, RecompileLoadedScript)
{
   const std::string script{"tsystem_compilemacro_reload.cxx"};
   auto writeScript = [&script](int value) {
      std::ofstream f{script};
      f << "int tsystemCompileMacroReload() { return " << value << "; }\n";
   };

   writeScript(1);
   ASSERT_TRUE(gSystem->CompileMacro(script.c_str(), "k"));
   EXPECT_EQ(gInterpreter->Calc("tsystemCompileMacroReload()"), 1);

   // Forcing the recompilation of the unmodified script keeps the loaded library.
   {
      ROOT::TestSupport::CheckDiagsRAII diags;
      diags.requiredDiag(kWarning, "ACLiC", "already loaded into this session", /*matchFullMessage=*/false);
      EXPECT_TRUE(gSystem->CompileMacro(script.c_str(), "kf"));
   }
   EXPECT_EQ(gInterpreter->Calc("tsystemCompileMacroReload()"), 1);

   // The modified script can not be recompiled and reloaded, with or without
   // forcing the recompilation. Make it newer than the library independently
   // of the clock resolution.
   writeScript(2);
   Long_t id = 0, size = 0, flags = 0, modtime = 0;
   ASSERT_EQ(gSystem->GetPathInfo(script.c_str(), &id, &size, &flags, &modtime), 0);
   ASSERT_EQ(gSystem->Utime(script.c_str(), modtime + 5, modtime + 5), 0);
   for (const char *opt : {"k", "kf"}) {
      ROOT::TestSupport::CheckDiagsRAII diags;
      diags.requiredDiag(kError, "ACLiC", "within the same session is not supported", /*matchFullMessage=*/false);
      EXPECT_FALSE(gSystem->CompileMacro(script.c_str(), opt)) << "option " << opt;
      EXPECT_EQ(gInterpreter->Calc("tsystemCompileMacroReload()"), 1) << "option " << opt;
   }
}
