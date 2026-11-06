# File: roottest/python/cpp/PyROOT_advancedtests.py
# Author: Wim Lavrijsen (LBNL, WLavrijsen@lbl.gov)
# Created: 06/04/05
# Last: 04/27/16

"""C++ advanced language interface unit tests for PyROOT package.

NOTE: most of the original test cases in this file were removed because they
are covered upstream in the cppjit test suite (bindings/pyroot/cppjit/test/),
which descends from the same original PyROOT tests: see test_advancedcpp.py,
test_templates.py, test_lowlevel.py, test_operators.py, test_fragile.py,
test_regression.py, test_stltypes.py and test_datatypes.py. What remains is
the std::complex test.
"""

import sys, os, unittest
sys.path.append(os.path.dirname(os.path.dirname(__file__)))

import ROOT
from common import *

__all__ = [
   'Cpp15StdComplex'
]

# Tests #17157
class Cpp15StdComplex( MyTestCase ):
   def testSum( self ):
      """Behaviour of std complex in operations"""
      import cppyy
      c = cppyy.gbl.std.complex['double'](1, 1)
      try:
         s = 1 + c
      except NotImplementedError:
         pass
      
      try:
         s = 1. + c
      except NotImplementedError:
         pass
      
      try:
         s = c + 1.
      except NotImplementedError:
         pass


## actual test run
if __name__ == '__main__':
   from MyTextTestRunner import MyTextTestRunner

   loader = unittest.TestLoader()
   testSuite = loader.loadTestsFromModule( sys.modules[ __name__ ] )

   runner = MyTextTestRunner( verbosity = 2 )
   result = not runner.run( testSuite ).wasSuccessful()

   sys.exit( result )
