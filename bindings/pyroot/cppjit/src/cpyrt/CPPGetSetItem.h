#ifndef CPYRT_CPPGETSETITEM_H
#define CPYRT_CPPGETSETITEM_H

// Bindings
#include "CPPMethod.h"

namespace cppjit::cpyrt {

class CPPSetItem : public CPPMethod {
public:
  using CPPMethod::CPPMethod;

public:
  PyCallable* Clone() override { return new CPPSetItem(*this); }
  PyObject* Call(CPPInstance*& self, cpyrt_PyArgs_t args, size_t nargsf,
                 PyObject* kwds, CallContext* ctxt) override;

protected:
  bool ProcessArgs(PyCallArgs& args) override;
  bool InitExecutor_(Executor*&, CallContext* ctxt = nullptr) override;
};

class CPPGetItem : public CPPMethod {
public:
  using CPPMethod::CPPMethod;

public:
  PyCallable* Clone() override { return new CPPGetItem(*this); }

protected:
  bool ProcessArgs(PyCallArgs& args) override;
};

} // namespace cppjit::cpyrt

#endif // !CPYRT_CPPGETSETITEM_H
