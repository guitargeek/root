// Author: Stephan Hageboeck, CERN  26 Apr 2019

/*****************************************************************************
 * RooFit
 * Authors:                                                                  *
 *   WV, Wouter Verkerke, UC Santa Barbara, verkerke@slac.stanford.edu       *
 *   DK, David Kirkby,    UC Irvine,         dkirkby@uci.edu                 *
 *                                                                           *
 * Copyright (c) 2000-2019, Regents of the University of California          *
 *                          and Stanford University. All rights reserved.    *
 *                                                                           *
 * Redistribution and use in source and binary forms,                        *
 * with or without modification, are permitted according to the terms        *
 * listed in LICENSE (http://roofit.sourceforge.net/license.txt)             *
 *****************************************************************************/

#include "VectorisedPDFTests.h"
#include "RooChiSquarePdf.h"

class TestChiSquarePdfinX : public PDFTest {
protected:
   TestChiSquarePdfinX() : PDFTest("ChiSquarePdf")
   {
      auto x = std::make_unique<RooRealVar>("x", "x", 0.1, 100);
      auto ndof = std::make_unique<RooRealVar>("ndof", "ndof of chiSquarePdf", 2, 1, 5);

      // Build chiSquarePdf p.d.f
      _pdf = std::make_unique<RooChiSquarePdf>("chiSquarePdf", "chiSquarePdf PDF", *x, *ndof);

      //      _variablesToPlot.add(x);

      _variables.addOwned(std::move(x));

      _parameters.addOwned(std::move(ndof));

      _toleranceCompareLogs = 5e-14;
   }
};

COMPARE_FIXED_VALUES_UNNORM(TestChiSquarePdfinX, CompareFixedValuesUnnorm)
COMPARE_FIXED_VALUES_NORM(TestChiSquarePdfinX, CompareFixedValuesNorm)
COMPARE_FIXED_VALUES_NORM_LOG(TestChiSquarePdfinX, CompareFixedNormLog)
FIT_TEST_BATCH(TestChiSquarePdfinX, RunBatch)

// The batch evaluation must agree with RooChiSquarePdf::evaluate() also at the
// boundary x = 0, where the pdf would be infinite for less than two degrees of
// freedom.
TEST(RooChiSquarePdf, BatchAtZero)
{
   RooRealVar x("x", "x", 0.0, 0.0, 10.0);
   RooRealVar ndof("ndof", "ndof", 1.5, 1, 5);
   RooChiSquarePdf pdf("chiSquarePdf", "chiSquarePdf", x, ndof);

   RooDataSet data{"data", "data", x};
   for (double xVal : {0.0, 0.5, 3.0}) {
      x.setVal(xVal);
      data.add(x);
   }

   RooArgSet normSet{x};
   std::vector<double> batchValues = getValues(pdf, data);
   for (int i = 0; i < data.numEntries(); ++i) {
      x.setVal(data.get(i)->getRealValue("x"));
      EXPECT_NEAR(batchValues[i], pdf.getVal(normSet), 1e-12) << "x = " << x.getVal();
   }
}
