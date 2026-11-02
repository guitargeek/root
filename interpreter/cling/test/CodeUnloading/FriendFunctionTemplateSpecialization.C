//------------------------------------------------------------------------------
// CLING - the C++ LLVM-based InterpreterG :)
//
// This file is dual-licensed: you can choose to license it under the University
// of Illinois Open Source License or the GNU Lesser General Public License. See
// LICENSE.TXT for details.
//------------------------------------------------------------------------------

// RUN: cat %s | %cling -Xclang -verify 2>&1 | FileCheck %s

// A friend declaration naming a specialization of a function template makes
// Sema create that specialization implicitly, without reporting it to the
// ASTConsumer. When the function template itself is not part of the unloaded
// transaction, the specialization used to survive the unloading of the class
// that instantiated it. Its signature still referred to the unloaded C<int>,
// so re-instantiating C<int> could not match the friend declaration to it.

namespace N {
  template <typename T> class C;
  template <typename T> int get(C<T>& c);
  template <typename T> class C {
    friend int N::get<T>(C<T>& c);
    int fVal = 7;
  };
  template <typename T> int get(C<T>& c) { return c.fVal; }
}

int use1() { N::C<int> c; return N::get(c); }
.undo
int use2() { N::C<int> c; return N::get(c); }
use2()
// CHECK: (int) 7

// expected-no-diagnostics
.q
