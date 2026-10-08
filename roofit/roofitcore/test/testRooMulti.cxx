#include <RooAddPdf.h>
#include <RooCategory.h>
#include <RooConstVar.h>
#include <RooDataSet.h>
#include <RooGaussian.h>
#include <RooHelpers.h>
#include <RooMultiPdf.h>
#include <RooMultiReal.h>
#include <RooRealVar.h>
#include <RooSimultaneous.h>
#include <RooBernstein.h>
#include <RooExponential.h>
#include <RooMinimizer.h>
#include <gtest/gtest.h>

#include <memory>

// Helper function to count parameters including x
int countFloatingParametersIncludingObservable(const RooAbsPdf &pdf)
{
   std::unique_ptr<RooArgSet> params{pdf.getParameters(RooArgSet())};
   int count = 0;
   for (auto *obj : *params) {
      auto *var = dynamic_cast<RooRealVar *>(obj);
      if (var && !var->isConstant()) {
         count++;
      }
   }

   return count;
}

TEST(RooMultiPdf, SelectsCorrectPdf)
{

   RooRealVar x("x", "x", -10, 10);
   x.setVal(2.0);

   RooRealVar m1("mean1", "mean1", 0.);
   RooRealVar s1("sigma1", "sigma1", 1., 0.001, 10.);
   RooRealVar m2("mean2", "mean2", 2.);
   RooRealVar s2("sigma2", "sigma2", 1., 0.001, 10.);
   RooGaussian gaus1("gaus1", "gaus1", x, m1, s1);
   RooGaussian gaus2("gaus2", "gaus2", x, m2, s2);

   RooCategory indx("my_special_index", "my_index");

   RooArgList list{gaus1, gaus2};

   RooMultiPdf pdf("mult", "multi_pdf", indx, list);

   RooArgSet normSet{x};

   indx.setIndex(0);
   EXPECT_EQ(pdf.getVal(normSet), gaus1.getVal(normSet));

   indx.setIndex(1);
   EXPECT_EQ(pdf.getVal(normSet), gaus2.getVal(normSet));
}

TEST(RooMultiPdfTest, FitConvergesAndReturnsReasonableResult)

{
   using namespace RooFit;
   const EvalBackend backend{EvalBackend::defaultValue()};

   RooRealVar x("x", "x", -10, 10);

   RooRealVar m1("mean1", "mean1", 0., -10, 10);
   RooRealVar s1("sigma1", "sigma1", 4., 0.001, 10.);
   RooRealVar m2("mean2", "mean2", 2., -10, 10);
   RooRealVar s2("sigma2", "sigma2", 4., 0.001, 10.);
   RooGaussian gaus1("gaus1", "gaus1", x, m1, s1);
   RooGaussian gaus2("gaus2", "gaus2", x, m2, s2);

   RooCategory indx("my_special_index", "my_index");
   indx.setConstant();

   RooMultiPdf multipdf("roomultipdf", "pdfs", indx, RooArgList{gaus1, gaus2});
   indx.setIndex(0); // choose first gaussian initially

   std::unique_ptr<RooDataSet> data{gaus1.generate(x, 1000)};

   // Fit 1 - RooMultiPdf fit

   std::unique_ptr<RooAbsReal> nll{multipdf.createNLL(*data, backend)};

   RooMinimizer minim{*nll};
   minim.setStrategy(0);
   int status = minim.minimize("Minuit2", "");

   // Resetting the initial parameters

   m1.setVal(0.);
   s1.setVal(4.);

   m1.setError(0.0);
   s1.setError(0.0);
   // Fit 2 - Reference fit
   std::unique_ptr<RooAbsReal> nll1{gaus1.createNLL(*data, backend)};

   RooMinimizer minim1{*nll1};
   minim1.setStrategy(0);
   int status1 = minim1.minimize("Minuit2", "");

   int n_param_gaus1 = countFloatingParametersIncludingObservable(gaus1);

   double first_fit = nll->getVal();
   double ref_fit = nll1->getVal() + 0.5 * n_param_gaus1; // 1.5 because the gaussian has 3 param*0.5
   // Now test the results
   EXPECT_EQ(status, 0) << "Fit 1 did not converge.";
   EXPECT_EQ(status1, 0) << "Fit 2 did not converge.";
   EXPECT_TRUE(std::isfinite(first_fit)) << "NLL is not finite.";
   EXPECT_TRUE(std::isfinite(ref_fit)) << "NLL1 is not finite.";
   EXPECT_DOUBLE_EQ(first_fit, ref_fit);

   // Check that the correct number of PDFs are present
   EXPECT_EQ(multipdf.getNumPdfs(), 2);

   //  check fitted parameter
   EXPECT_NEAR(m1.getVal(), 0.0, 0.2);
   EXPECT_NEAR(s1.getVal(), 4.0, 0.2);

   // Check whether RooMultiPdf chooses the correct index

   for (int i = 0; i < multipdf.getNumPdfs(); ++i) {

      indx.setIndex(i);

      std::unique_ptr<RooAbsReal> nll_multi{multipdf.createNLL(*data, backend)};

      RooAbsPdf *selectedPdf = multipdf.getPdf(i);
      std::unique_ptr<RooAbsReal> nll_direct{selectedPdf->createNLL(*data, backend)};

      int n_param = countFloatingParametersIncludingObservable(*selectedPdf);

      double multi = nll_multi->getVal();
      double direct = nll_direct->getVal() + 0.5 * n_param;

      std::cout << "PDF index " << i << ": n_param = " << n_param << ", direct+penalty = " << direct
                << ", multipdf = " << multi << std::endl;

      EXPECT_NEAR(multi, direct, 1e-6) << "Mismatch at index " << i;
   }
}

TEST(RooMultiPdfTest, PenaltyTermIsAppliedCorrectly)
{
   using namespace RooFit;
   const EvalBackend backend = EvalBackend::defaultValue();

   RooRealVar x("x", "x", -10, 10);

   RooRealVar mean("mean", "mean", 0, -5, 5);
   RooRealVar sigma("sigma", "sigma", 1, 0.1, 10);

   RooGaussian gauss1("gauss1", "gauss1", x, mean, sigma);
   RooGaussian gauss2("gauss2", "gauss2", x, mean, sigma);

   RooCategory index("index", "index");

   RooArgList pdfList(gauss1, gauss2);

   RooMultiPdf multiPdf("multiPdf", "multiPdf", index, pdfList);
   index.setConstant();

   index.setIndex(0);

   std::unique_ptr<RooDataSet> data{gauss1.generate(x, 100)};

   std::unique_ptr<RooAbsReal> nll_gauss1{gauss1.createNLL(*data, backend)};

   std::unique_ptr<RooAbsReal> nll_multi{multiPdf.createNLL(*data, backend)};

   double val_gauss1 = nll_gauss1->getVal();
   double val_multi = nll_multi->getVal();
   int n_params = countFloatingParametersIncludingObservable(gauss1);

   const double expected_penalty = 0.5 * n_params;
   const double delta = val_multi - val_gauss1;

   std::cout << "NLL(gauss1):     " << val_gauss1 << std::endl;
   std::cout << "NLL(multiPdf):   " << val_multi << std::endl;
   std::cout << "Expected penalty: " << expected_penalty << std::endl;
   std::cout << "Delta:           " << delta << std::endl;

   EXPECT_TRUE(std::isfinite(val_gauss1));
   EXPECT_TRUE(std::isfinite(val_multi));

   EXPECT_NEAR(delta, expected_penalty, 1e-6) << "Penalty term not correctly applied.";
}

// Test that the minimizer can correctly work even with disconnected floating
// parameters (it is expected to temporarily freeze them during the
// minimization).
TEST(RooMultiPdfTest, Minimization)
{
   RooRealVar x("x", "x", -10, 10);

   RooRealVar m1("mean1", "mean1", 0.);
   RooRealVar s1("sigma1", "sigma1", 4., 0.001, 10.);

   RooRealVar m2("mean2", "mean2", 0.5);
   RooRealVar s2("sigma2", "sigma2", 4., 0.001, 10.);

   RooGaussian gaus1("gaus1", "gaus1", x, m1, s1);
   RooGaussian gaus2("gaus2", "gaus2", x, m2, s2);

   RooCategory indx("my_special_index", "my_index");

   RooMultiPdf pdf("mult", "multi_pdf", indx, RooArgList{gaus1, gaus2});

   indx.setConstant();

   std::unique_ptr<RooAbsData> data{pdf.generate(x, 10000)};

   // Move parameter away from the value used to generate the dataset in order
   // to make the fit non-trivial.
   s1.setVal(3.);
   s2.setVal(3.);

   std::unique_ptr<RooAbsReal> nll1{gaus1.createNLL(*data)};
   std::unique_ptr<RooAbsReal> nll2{gaus2.createNLL(*data)};
   std::unique_ptr<RooAbsReal> nll{pdf.createNLL(*data)};

   const int nParams1 = 1 + 1; // plus one observable
   const int nParams2 = 1 + 1; // plus one observable

   int printLevel = -1;
   int nPdfs = 2;

   RooArgSet params{s1, s2};
   RooArgSet origParams;
   params.snapshot(origParams);

   RooMinimizer minim1{*nll1};
   minim1.setPrintLevel(printLevel);
   minim1.minimize("Minuit2", "");
   // Manually adding the penalty term
   double nllVal1 = nll1->getVal() + 0.5 * nParams1;
   params.assign(origParams);

   RooMinimizer minim2{*nll2};
   minim2.setPrintLevel(printLevel);
   minim2.minimize("Minuit2", "");
   double nllVal2 = nll2->getVal() + 0.5 * nParams2;
   params.assign(origParams);

   std::vector<double> multiNllVals;

   RooMinimizer minim{*nll};
   minim.setPrintLevel(printLevel);

   // Reuse the same minimizer to minimize for the different pdf choices one
   // after the other.
   for (int i = 0; i < nPdfs; ++i) {
      indx.setIndex(i);
      minim.minimize("Minuit2", "");
      multiNllVals.push_back(nll->getVal());
      params.assign(origParams);
   }

   // Validate the results. The minimizations are independent, so the minima
   // only agree up to the convergence tolerance of Minuit.
   EXPECT_NEAR(multiNllVals[0], nllVal1, 1e-2);
   EXPECT_NEAR(multiNllVals[1], nllVal2, 1e-2);
}
TEST(RooMultiReal, SelectsCorrectModel)
{
   RooRealVar x("x", "x", -10, 10);
   x.setVal(2.0);

   RooRealVar model1("model1", "model1", 5.0);
   RooRealVar model2("model2", "model2", 10.0);

   RooCategory indx("index", "index");

   RooArgList models{model1, model2};

   RooMultiReal multiReal("multiReal", "multi_real", indx, models);

   RooArgSet normSet{x};

   indx.setIndex(0);
   EXPECT_DOUBLE_EQ(multiReal.getVal(normSet), model1.getVal());

   indx.setIndex(1);
   EXPECT_DOUBLE_EQ(multiReal.getVal(normSet), model2.getVal());
}

TEST(RooMultiReal, EvaluateAndParameterAccess_Hook)
{
   RooRealVar x("x", "x", -10, 10);

   RooRealVar model1("model1", "model1", 5.0, 0., 10.);
   RooRealVar model2("model2", "model2", 10.0, 5., 15.);

   RooCategory indx("index", "index");

   RooMultiReal multiReal("multiReal", "multi_real", indx, RooArgList{model1, model2});

   indx.setIndex(0);
   EXPECT_EQ(multiReal.getVal(), model1.getVal());

   indx.setIndex(1);
   EXPECT_EQ(multiReal.getVal(), model2.getVal());

   // Prepare the observables
   RooArgSet observables(x);

   // Prepare an empty parameter list for getParametersHook to fill
   RooArgSet params;
   indx.setIndex(0);
   multiReal.getParameters(&observables, params, true);
   EXPECT_TRUE(params.find("model1") != nullptr);
   EXPECT_TRUE(params.find("model2") == nullptr);
   EXPECT_TRUE(params.find("index") != nullptr);

   indx.setIndex(1);
   multiReal.getParameters(&observables, params, true);
   EXPECT_TRUE(params.find("model1") == nullptr);
   EXPECT_TRUE(params.find("model2") != nullptr);
}
TEST(RooMultiPdf, StripDisconnectedParameterTest)
{
   // Observable
   RooRealVar x("x", "x", -10, 10);

   // Parameters for two Gaussians
   RooRealVar mean1("mean1", "mean1", 0.0, -5.0, 5.0);
   RooRealVar sigma1("sigma1", "sigma1", 1.0, 0.1, 10.0);
   RooGaussian gauss1("gauss1", "gauss1", x, mean1, sigma1);

   RooRealVar mean2("mean2", "mean2", 2.0, -5.0, 5.0);
   RooRealVar sigma2("sigma2", "sigma2", 2.0, 0.1, 10.0);
   RooGaussian gauss2("gauss2", "gauss2", x, mean2, sigma2);

   // Category index
   RooCategory cat("cat", "cat");
   cat.defineType("first", 0);
   cat.defineType("second", 1);

   RooArgList pdfs(gauss1, gauss2);
   RooMultiPdf multiPdf("multiPdf", "multiPdf", cat, pdfs);

   RooArgSet observables(x);
   RooArgSet params;

   // --- Case 1: stripDisconnected = true ---
   cat.setIndex(0);
   multiPdf.getParameters(&observables, params, true);

   EXPECT_TRUE(params.find("mean1") != nullptr);
   EXPECT_TRUE(params.find("sigma1") != nullptr);

   EXPECT_TRUE(params.find("mean2") == nullptr);  // should be stripped out
   EXPECT_TRUE(params.find("sigma2") == nullptr); // should be stripped out

   // --- Case 2: stripDisconnected = false ---
   params.removeAll();
   cat.setIndex(0);
   multiPdf.getParameters(&observables, params, false);

   // Now both models' parameters should be present
   EXPECT_TRUE(params.find("mean1") != nullptr);
   EXPECT_TRUE(params.find("sigma1") != nullptr);
   EXPECT_TRUE(params.find("mean2") != nullptr);
   EXPECT_TRUE(params.find("sigma2") != nullptr);

   // --- Case 3: below an integral, which has the parameters of the integrand as servers ---
   std::unique_ptr<RooAbsReal> integral{multiPdf.createIntegral(x)};
   params.removeAll();
   integral->getParameters(nullptr, params, true);

   EXPECT_TRUE(params.find("mean1") != nullptr);
   EXPECT_TRUE(params.find("mean2") == nullptr);
}

// The penalty from ParameterCountPenalty() follows the selected pdf (GitHub issue #23454).
TEST(RooMultiPdf, ParameterCountPenalty)
{
   using namespace RooFit;

   RooRealVar x("x", "x", -10, 10);
   RooRealVar lambda("lambda", "lambda", -0.1, -1., 0.);
   RooRealVar mean("mean", "mean", 0., -5., 5.);
   RooRealVar sigma("sigma", "sigma", 2., 0.1, 10.);
   RooExponential expo("expo", "expo", x, lambda);
   RooGaussian gauss("gauss", "gauss", x, mean, sigma);
   RooCategory index("index", "index");
   RooMultiPdf multiPdf("multiPdf", "multiPdf", index, {expo, gauss});

   std::unique_ptr<RooDataSet> data{gauss.generate(x, 100)};

   for (EvalBackend backend : {EvalBackend::Cpu(), EvalBackend::CodegenNoGrad()}) {
      index.setIndex(1);
      std::unique_ptr<RooAbsReal> nll{multiPdf.createNLL(*data, backend, ParameterCountPenalty(0.5))};
      std::unique_ptr<RooAbsReal> nllRef{multiPdf.createNLL(*data, backend)};
      EXPECT_DOUBLE_EQ(nll->getVal(), nllRef->getVal());

      index.setIndex(0);
      EXPECT_DOUBLE_EQ(nll->getVal(), nllRef->getVal() - 0.5);

      // Fixing a parameter after the creation doesn't change the penalty
      lambda.setConstant(true);
      EXPECT_DOUBLE_EQ(nll->getVal(), nllRef->getVal() - 0.5);
      lambda.setConstant(false);
   }

   RooHelpers::HijackMessageStream hijack(RooFit::ERROR, RooFit::InputArguments);
   EXPECT_THROW(std::unique_ptr<RooAbsReal>{multiPdf.createNLL(*data, ModularL(true), ParameterCountPenalty(0.5))},
                std::invalid_argument);
}

// Parameters shared by several pdfs are counted once.
TEST(RooMultiPdf, ParameterCountPenaltySharedParameters)
{
   RooRealVar x("x", "x", 0, 10);
   RooRealVar lambda("lambda", "lambda", -0.3, -1., 0.);
   RooRealVar mean("mean", "mean", 5., 0., 10.);
   RooRealVar sigmaA("sigmaA", "sigmaA", 2., 0.1, 10.);
   RooRealVar sigmaB("sigmaB", "sigmaB", 2., 0.1, 10.);
   RooExponential expo("expo", "expo", x, lambda);
   RooGaussian gaussA("gaussA", "gaussA", x, mean, sigmaA);
   RooGaussian gaussB("gaussB", "gaussB", x, mean, sigmaB);
   RooCategory indexA("indexA", "indexA");
   RooCategory indexB("indexB", "indexB");
   RooMultiPdf multiA("multiA", "multiA", indexA, {expo, gaussA});
   RooMultiPdf multiB("multiB", "multiB", indexB, {gaussB, expo});

   RooCategory channel("channel", "channel", {{"A", 0}, {"B", 1}});
   RooSimultaneous sim("sim", "sim", {{"A", &multiA}, {"B", &multiB}}, channel);

   std::unique_ptr<RooDataSet> dataA{gaussA.generate(x, 100)};
   std::unique_ptr<RooDataSet> dataB{gaussB.generate(x, 100)};
   RooDataSet data("data", "data", x, RooFit::Index(channel),
                   RooFit::Import({{"A", dataA.get()}, {"B", dataB.get()}}));

   // Created with {lambda, mean, sigmaB}
   std::unique_ptr<RooAbsReal> nll{sim.createNLL(data, RooFit::ParameterCountPenalty(1.))};
   std::unique_ptr<RooAbsReal> nllRef{sim.createNLL(data)};

   auto penalty = [&](int iA, int iB) {
      indexA.setIndex(iA);
      indexB.setIndex(iB);
      return nll->getVal() - nllRef->getVal();
   };
   EXPECT_NEAR(penalty(1, 0), 0., 1e-9);  // {mean, sigmaA, sigmaB}
   EXPECT_NEAR(penalty(0, 1), -2., 1e-9); // {lambda}
   EXPECT_NEAR(penalty(1, 1), 0., 1e-9);  // {lambda, mean, sigmaA}
}

// The parameters below the normalization integral of an extended fit in a
// range are counted too.
TEST(RooMultiPdf, ParameterCountPenaltyExtendedRange)
{
   using namespace RooFit;

   RooRealVar x("x", "x", 0, 10);
   x.setRange("fitRange", 0, 5);
   RooRealVar lambda("lambda", "lambda", -0.3, -1., 0.);
   RooRealVar mean("mean", "mean", 5., 0., 10.);
   RooRealVar sigma("sigma", "sigma", 2., 0.1, 10.);
   RooExponential expo("expo", "expo", x, lambda);
   RooGaussian gauss("gauss", "gauss", x, mean, sigma);
   RooCategory index("index", "index");
   RooMultiPdf multiPdf("multiPdf", "multiPdf", index, {expo, gauss});
   RooRealVar n("n", "n", 100., 0., 1000.);
   RooAddPdf model("model", "model", {multiPdf}, {n});

   std::unique_ptr<RooDataSet> data{expo.generate(x, 100)};

   index.setIndex(0);
   std::unique_ptr<RooAbsReal> nll{model.createNLL(*data, Range("fitRange"), ParameterCountPenalty(1.))};
   std::unique_ptr<RooAbsReal> nllRef{model.createNLL(*data, Range("fitRange"))};

   index.setIndex(1);
   EXPECT_DOUBLE_EQ(nll->getVal(), nllRef->getVal() + 1.);
}

// RooMinimizer::minimize() profiles floating index categories, comparing the
// minima including the penalty.
TEST(RooMultiPdf, ParameterCountPenaltyDiscreteProfiling)
{
   RooRealVar x("x", "x", 0, 10);
   RooRealVar lambda1("lambda1", "lambda1", -0.2, -5., 0.);
   RooRealVar lambda2("lambda2", "lambda2", -2., -5., 0.);
   RooRealVar frac("frac", "frac", 0.5, 0., 1.);
   RooExponential expo1("expo1", "expo1", x, lambda1);
   RooExponential expo2("expo2", "expo2", x, lambda2);
   RooAddPdf sum("sum", "sum", {expo1, expo2}, frac);
   RooCategory index("index", "index");
   RooMultiPdf multiPdf("multiPdf", "multiPdf", index, {expo1, sum});

   std::unique_ptr<RooDataSet> data{sum.generate(x, 1000)};

   auto bestIndex = [&](double perParameter) {
      index.setIndex(1);
      std::unique_ptr<RooAbsReal> nll{multiPdf.createNLL(*data, RooFit::ParameterCountPenalty(perParameter))};
      RooMinimizer minim{*nll};
      minim.setPrintLevel(-1);
      minim.minimize("Minuit2", "");
      return index.getCurrentIndex();
   };
   EXPECT_EQ(bestIndex(0.), 1);
   // A penalty much larger than the improvement from the two extra parameters
   EXPECT_EQ(bestIndex(1000.), 0);
}

TEST(RooMultiReal, ParameterCountPenalty)
{
   RooRealVar x("x", "x", -10, 10);
   RooConstVar zero("zero", "zero", 0.);
   RooRealVar mean("mean", "mean", 0., -5., 5.);
   RooRealVar sigma("sigma", "sigma", 2., 0.1, 10.);
   RooCategory index("index", "index");
   RooMultiReal meanChoice("meanChoice", "meanChoice", index, {zero, mean});
   RooGaussian gauss("gauss", "gauss", x, meanChoice, sigma);

   std::unique_ptr<RooDataSet> data{gauss.generate(x, 100)};

   index.setIndex(0);
   std::unique_ptr<RooAbsReal> nll{gauss.createNLL(*data, RooFit::ParameterCountPenalty(1.))};
   std::unique_ptr<RooAbsReal> nllRef{gauss.createNLL(*data)};

   index.setIndex(1);
   EXPECT_DOUBLE_EQ(nll->getVal(), nllRef->getVal() + 1.);
}
