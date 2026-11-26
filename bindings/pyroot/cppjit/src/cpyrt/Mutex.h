#ifndef CPYRT_MUTEX_H
#define CPYRT_MUTEX_H

#include "Python.h"

#include <mutex> // for std::lock_guard

namespace cppjit::cpyrt {

// Lock for internal state of the bindings that the GIL protects otherwise, so
// a no-op unless Python is free-threaded. Hold it only around accesses to that
// state, never across calls into Python or C++, so that it can't deadlock.
class Mutex {
public:
#ifdef Py_GIL_DISABLED
  void lock() { PyMutex_Lock(&fMutex); }
  void unlock() { PyMutex_Unlock(&fMutex); }

private:
  PyMutex fMutex{};
#else
  void lock() {}
  void unlock() {}
#endif
};

} // namespace cppjit::cpyrt

#endif // !CPYRT_MUTEX_H
