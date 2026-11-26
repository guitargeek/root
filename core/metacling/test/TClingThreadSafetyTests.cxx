#include <stdexcept>
#include <thread>

#include <gtest/gtest.h>

#include <ROOT/TestSupport.hxx>

#include "TInterpreter.h"
#include "TROOT.h"

// User code that throws must leave the interpreter lock as ProcessLine() took
// it: unlocking it twice is reported as an error, and leaving it locked would
// block other threads.
TEST(TClingThreadSafety, ExceptionFromUserCode)
{
   ROOT::EnableThreadSafety();
   gInterpreter->Declare("void TClingThreadSafety_Throw() { throw std::runtime_error(\"thrown\"); }");

   {
      ROOT::TestSupport::CheckDiagsRAII diags;
      EXPECT_THROW(gInterpreter->ProcessLine("TClingThreadSafety_Throw();"), std::runtime_error);
   }

   std::thread other([] { EXPECT_EQ(gInterpreter->ProcessLine("41 + 1;"), 42); });
   other.join();
}
