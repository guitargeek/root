#include "gtest/gtest.h"

#include "ROOT/TestSupport.hxx"

#include "TSelector.h"
#include "TSystem.h"
#include "TTree.h"

#include <fstream>
#include <memory>
#include <string>

// A selector that was modified after being compiled and loaded can not be
// recompiled and reloaded by ACLiC (https://github.com/root-project/root/issues/7199).
// TSelector::GetSelector must then fail instead of silently returning the
// previously loaded version.
TEST(TSelectorGetSelector, ModifiedCompiledSelector)
{
   const std::string script{"TSelectorGetSelectorReload.cxx"};
   auto writeSelector = [&script](int value) {
      std::ofstream f{script};
      f << "#include \"TSelector.h\"\n"
           "class TSelectorGetSelectorReload : public TSelector {\n"
           "public:\n"
           "   int GetValue() const { return " << value << "; }\n"
           "   ClassDefOverride(TSelectorGetSelectorReload, 0);\n"
           "};\n";
   };
   const std::string loadName = script + "+";

   writeSelector(1);
   std::unique_ptr<TSelector> sel{TSelector::GetSelector(loadName.c_str())};
   ASSERT_NE(sel, nullptr);
   EXPECT_STREQ(sel->ClassName(), "TSelectorGetSelectorReload");

   // Make the selector newer than its library independently of the clock resolution.
   writeSelector(2);
   Long_t id = 0, size = 0, flags = 0, modtime = 0;
   ASSERT_EQ(gSystem->GetPathInfo(script.c_str(), &id, &size, &flags, &modtime), 0);
   ASSERT_EQ(gSystem->Utime(script.c_str(), modtime + 5, modtime + 5), 0);

   ROOT::TestSupport::CheckDiagsRAII diags;
   diags.requiredDiag(kError, "ACLiC", "within the same session is not supported", /*matchFullMessage=*/false);
   diags.requiredDiag(kError, "TSelector::GetSelector", "failed to load the selector", /*matchFullMessage=*/false);
   EXPECT_EQ(TSelector::GetSelector(loadName.c_str()), nullptr);
}
