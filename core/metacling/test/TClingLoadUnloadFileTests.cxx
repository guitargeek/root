#include <cstdio>
#include <fstream>

#include <string>
#include <thread>
#include <vector>

#include <gtest/gtest.h>

#include <ROOT/TestSupport.hxx>

#include "TInterpreter.h"
#include "TROOT.h"
#include "TSystem.h"

#if defined(_WIN32)
   const char *suffix = ".dll";
#else
   const char *suffix = ".so";
#endif

const static std::string code_template{R"(
#ifndef TCLINGLOADUNLOADFILETESTS_HELPER_%s
#define TCLINGLOADUNLOADFILETESTS_HELPER_%s
bool %s_%s(double x, double val)
{
    return x > val;
}
#endif
)"};

void write_n_helpers(const std::string &basename, unsigned int n)
{
   for (unsigned int i = 0; i < n; i++) {
      char buffer[300];
      const auto itos = std::to_string(i);
      std::snprintf(buffer, 300, code_template.c_str(), itos.c_str(), itos.c_str(), basename.c_str(), itos.c_str());
      std::string library_file{basename + "_" + itos + ".cpp"};
      std::ofstream myfile{library_file};
      myfile << buffer;
   }
}

void compile_n_macros(const std::string &basename, unsigned int n)
{
   for (unsigned int i = 0; i < n; i++) {
      std::string library_file{basename + "_" + std::to_string(i) + ".cpp"};
      gSystem->CompileMacro(library_file.c_str(), "O");
   }
}

void load_unload(const std::string &basename, unsigned int n)
{
   std::string library_so{basename + "_" + std::to_string(n) + "_cpp" + suffix};

   for (int i = 0; i < 100; i++) {
      EXPECT_EQ(gInterpreter->LoadFile(library_so.c_str()), 0) << "Failed to load " << library_so << std::endl;
      EXPECT_EQ(gInterpreter->UnloadFile(library_so.c_str()), 0) << "Failed to unload " << library_so << std::endl;
   }
}

void remove_n_library_artifacts(const std::string &basename, unsigned int n)
{
   for (unsigned int i = 0; i < n; i++) {
      std::string library_basename{basename + "_" + std::to_string(i)};
      std::string library_file{library_basename + ".cpp"};
      std::string library_d{library_basename + "_cpp.d"};
      std::string library_pcm{library_basename + "_cpp_ACLiC_dict_rdict.pcm"};

      std::remove(library_file.c_str());
      std::remove(library_d.c_str());
      std::remove(library_pcm.c_str());
   }
}

// A friend declaration that names a specialization of a function template
// declared in an earlier transaction makes Sema create that specialization
// implicitly, without reporting it to cling. Unloading the file has to
// unregister it again, otherwise its signature keeps referring to the unloaded
// C<int> and the next instantiation of C<int> fails to match the friend
// (https://github.com/root-project/root/issues/7199).
TEST(TClingLoadUnloadFile, ImplicitFunctionTemplateSpecialization)
{
   const std::string header{"tclingloadunload_friendspec.h"};
   const std::string user{"tclingloadunload_friendspec_user.h"};
   {
      std::ofstream f{header};
      f << R"(
#ifndef TCLINGLOADUNLOAD_FRIENDSPEC_H
#define TCLINGLOADUNLOAD_FRIENDSPEC_H
namespace FriendSpec {
template <typename T> class C;
template <typename T> int get(C<T> &c);
template <typename T> class C {
   friend int FriendSpec::get<T>(C<T> &c);
   int fVal = 7;
};
template <typename T> int get(C<T> &c) { return c.fVal; }
} // namespace FriendSpec
#endif
)";
      std::ofstream g{user};
      g << "#include \"" << header << "\"\n"
        << "inline int useFriendSpec() { FriendSpec::C<int> c; return FriendSpec::get(c); }\n";
   }

   // The function template stays declared while its specialization is unloaded.
   EXPECT_TRUE(gInterpreter->Declare(("#include \"" + header + "\"").c_str()));
   for (int i = 0; i < 2; ++i) {
      EXPECT_EQ(gInterpreter->LoadFile(user.c_str()), 0) << "Failed to load " << user << " (round " << i << ")";
      EXPECT_EQ(gInterpreter->Calc("useFriendSpec()"), 7) << "round " << i;
      EXPECT_EQ(gInterpreter->UnloadFile(user.c_str()), 0) << "Failed to unload " << user << " (round " << i << ")";
   }
   // The headers are intentionally not removed: clang's FileManager identifies
   // files by inode, and a header written by a later test could reuse the
   // inode of a removed one, inheriting its include guard state.
}

// After unloading the most recently loaded file, symbols that cling resolves
// from the host process (through dlsym) were defined with the resource tracker
// of the unloaded transaction. That fails with "Resource tracker became
// defunct" and the lookup never returns, e.g. in ROOT::EnableThreadSafety().
TEST(TClingLoadUnloadFile, HostSymbolLookupAfterUnload)
{
   const std::string header{"tclingloadunload_hostsym.h"};
   {
      std::ofstream f{header};
      f << "inline int hostSymAfterUnload() { return 3; }\n";
   }
   EXPECT_EQ(gInterpreter->LoadFile(header.c_str()), 0) << "Failed to load " << header;
   EXPECT_EQ(gInterpreter->Calc("hostSymAfterUnload()"), 3);
   EXPECT_EQ(gInterpreter->UnloadFile(header.c_str()), 0) << "Failed to unload " << header;
   // A symbol of the ROOT libraries that no interpreted code referenced so far.
   EXPECT_NE(gInterpreter->FindSym("ROOT_TThread_Initialize"), nullptr);
   // Not removed, see ImplicitFunctionTemplateSpecialization.
}

TEST(TClingLoadUnloadFile, ConcurrentLoadUnloadSameLib)
{
   ROOT::EnableThreadSafety();

   std::string basename{"concurrent_load_unload_same_lib"};
   // All threads will load/unload the same library
   unsigned int n_libraries = 1;
   write_n_helpers(basename, n_libraries);

   compile_n_macros(basename, n_libraries);

   unsigned int n_threads = 5;
   std::vector<std::thread> threads;
   threads.reserve(n_threads);
   for (unsigned int i = 0; i < n_threads; i++) {
      threads.emplace_back(load_unload, basename, 0); // Only one shared library for all threads
   }
   for (auto &thread : threads) {
      thread.join();
   }

   remove_n_library_artifacts(basename, n_libraries);
}

TEST(TClingLoadUnloadFile, ConcurrentLoadUnloadOneLibPerThread)
{
   ROOT::EnableThreadSafety();

   std::string basename{"concurrent_load_unload_one_lib_per_thread"};
   // Every thread loads/unloads a different library
   unsigned int n_libraries = 5;
   write_n_helpers(basename, n_libraries);

   compile_n_macros(basename, n_libraries);

   std::vector<std::thread> threads;
   threads.reserve(n_libraries);
   for (unsigned int i = 0; i < n_libraries; i++) {
      threads.emplace_back(load_unload, basename, i);
   }
   for (auto &thread : threads) {
      thread.join();
   }

   remove_n_library_artifacts(basename, n_libraries);
}
