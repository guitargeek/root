/*
 * Project: RooFit
 * Authors:
 *   Garima Singh, CERN 2023
 *   Jonas Rembser, CERN 2024
 *
 * Copyright (c) 2024, CERN
 *
 * Redistribution and use in source and binary forms,
 * with or without modification, are permitted according to the terms
 * listed in LICENSE (http://roofit.sourceforge.net/license.txt)
 */

#include <RooFit/CodegenImpl.h>

#include <RooFit/CodegenContext.h>

#include <RooAddPdf.h>
#include <RooAddition.h>
#include <RooBernstein.h>
#include <RooBifurGauss.h>
#include <RooCBShape.h>
#include <RooCategory.h>
#include <RooChebychev.h>
#include <RooConstVar.h>
#include <RooConstraintSum.h>
#include <RooEffProd.h>
#include <RooEfficiency.h>
#include <RooExponential.h>
#include <RooExtendPdf.h>
#include <RooFit/Detail/RooNLLVarNew.h>
#include <RooFit/Detail/RooChannelIndicatorPdf.h>
#include <RooFit/Detail/RooNormalizedPdf.h>
#include <RooFormulaVar.h>
#include <RooFunctor1DBinding.h>
#include <RooFunctorBinding.h>
#include <RooGamma.h>
#include <RooGaussian.h>
#include <RooGenericPdf.h>
#include <RooHistFunc.h>
#include <RooHistPdf.h>
#include <RooLandau.h>
#include <RooLognormal.h>
#include <RooMultiPdf.h>
#include <RooMultiVarGaussian.h>
#include <RooONNXFunc.h>
#include <RooParamHistFunc.h>
#include <RooPoisson.h>
#include <RooPolyVar.h>
#include <RooPolynomial.h>
#include <RooProdPdf.h>
#include <RooProduct.h>
#include <RooRatio.h>
#include <RooRealIntegral.h>
#include <RooRealSumFunc.h>
#include <RooRealSumPdf.h>
#include <RooRealVar.h>
#include <RooRecursiveFraction.h>
#include <RooSimultaneous.h>
#include <RooStats/HistFactory/FlexibleInterpVar.h>
#include <RooStats/HistFactory/ParamHistFunc.h>
#include <RooStats/HistFactory/PiecewiseInterpolation.h>
#include <RooUniform.h>
#include <RooWrapperPdf.h>

#include "RooFitImplHelpers.h"

#include <TInterpreter.h>

#include <locale>
#include <unordered_set>

namespace RooFit::Experimental {

namespace {

/// Code for the sum of the logarithms of the given servers of `in`. Each term
/// is added in a separate statement, because the compiler and Clad recurse for
/// every operator of an expression, which overflows the stack for sums with
/// several thousand terms.
std::string sumOfLogs(RooAbsArg const &in, RooAbsCollection const &args, CodegenContext &ctx)
{
   const std::string sum = ctx.getTmpVarName();
   ctx.addToCodeBody(&in, "double " + sum + " = 0.0;\n");
   for (RooAbsArg *arg : args) {
      ctx.addToCodeBody(&in, sum + " += " + ctx.getLogResult(*arg) + ";\n");
   }
   return sum;
}

// Return a stringy-field version of the value, formatted to maximum precision.
std::string doubleToString(double val)
{
   std::stringstream ss;
   // The formatting must not depend on the global locale: a comma decimal
   // separator (e.g. from a German locale) would corrupt the generated C++.
   ss.imbue(std::locale::classic());
   ss << std::setprecision(std::numeric_limits<double>::max_digits10) << val;
   return ss.str();
}

std::string mathFunc(std::string const &name)
{
   return "RooFit::Detail::MathFuncs::" + name;
}

void rooHistTranslateImpl(RooAbsArg const &arg, CodegenContext &ctx, int intOrder, RooDataHist const &dataHist,
                          const RooArgSet &obs, bool correctForBinSize, bool cdfBoundaries)
{
   if (intOrder != 0 && !(!cdfBoundaries && !correctForBinSize && intOrder == 1 && obs.size() == 1)) {
      ooccoutE(&arg, InputArguments) << "RooHistPdf::weight(" << arg.GetName()
                                     << ") ERROR: codegen currently only supports non-interpolation cases."
                                     << std::endl;
      return;
   }

   if (intOrder == 1) {
      RooAbsBinning const &binning = *dataHist.getBinnings()[0];
      std::string weightArr = dataHist.declWeightArrayForCodeSquash(ctx, correctForBinSize);
      ctx.addResult(&arg, ctx.buildCall(mathFunc("interpolate1d"), binning.lowBound(), binning.highBound(), *obs[0],
                                        binning.numBins(), weightArr));
      return;
   }
   std::string const &offset = dataHist.calculateTreeIndexForCodeSquash(ctx, obs);
   std::string weightArr = dataHist.declWeightArrayForCodeSquash(ctx, correctForBinSize);
   ctx.addResult(&arg, "(" + weightArr + ")[" + offset + "]");
}

std::string
realSumPdfTranslateImpl(CodegenContext &ctx, RooArgList const &funcList, RooArgList const &coefList, bool normalize)
{
   bool noLastCoeff = funcList.size() != coefList.size();

   // Decide the scope from the inputs rather than from the RooRealSumPdf
   // itself: this function is also used for the integral of the sum, whose
   // inputs are the integrals of the components. Those usually don't depend
   // on the data even though the sum does, and then the code must not end up
   // inside the event loop, because the integral is also the expected number
   // of events that the extended likelihood uses after the loop.
   bool scopeIndependent = true;
   for (RooAbsArg const *func : funcList) {
      scopeIndependent = scopeIndependent && ctx.isScopeIndependent(func);
   }
   for (RooAbsArg const *coef : coefList) {
      scopeIndependent = scopeIndependent && ctx.isScopeIndependent(coef);
   }
   auto addCode = [&](std::string const &code) { ctx.addToCodeBody(code, scopeIndependent); };

   // If all but one of the functions are constant zero, collapse the sum to
   // the single surviving term, without emitting the arrays and the
   // accumulation loop that the AD tooling would otherwise tape for every
   // event. This is the situation inside the per-channel functions of a
   // compiled simultaneous mixture, where the gated terms of the foreign
   // channels are folded away (see tryCodegenMixtureChannels()).
   if (!noLastCoeff && !normalize) {
      int iNonZero = -1;
      bool multipleNonZero = false;
      for (std::size_t i = 0; i < funcList.size(); ++i) {
         if (ctx.getResult(funcList[i]) != "0.0") {
            multipleNonZero = iNonZero >= 0;
            if (multipleNonZero) {
               break;
            }
            iNonZero = static_cast<int>(i);
         }
      }
      if (!multipleNonZero && iNonZero >= 0) {
         std::string sum = ctx.getTmpVarName();
         addCode("const double " + sum + " = " + ctx.getResult(funcList[iNonZero]) + " * " +
                 ctx.getResult(coefList[iNonZero]) + ";\n");
         return sum;
      }
   }

   std::string const &funcName = ctx.buildArg(funcList);
   std::string const &coeffName = ctx.buildArg(coefList);
   std::string const &coeffSize = std::to_string(coefList.size());

   std::string sum = ctx.getTmpVarName();
   std::string coeffSum = ctx.getTmpVarName();
   addCode("double " + sum + " = 0;\ndouble " + coeffSum + "= 0;\n");

   std::string iterator = "i_" + ctx.getTmpVarName();
   std::string subscriptExpr = "[" + iterator + "]";

   std::string code = "for(int " + iterator + " = 0; " + iterator + " < " + coeffSize + "; " + iterator + "++) {\n" +
                      sum + " += " + funcName + subscriptExpr + " * " + coeffName + subscriptExpr + ";\n";
   code += coeffSum + " += " + coeffName + subscriptExpr + ";\n";
   code += "}\n";

   if (noLastCoeff) {
      code += sum + " += " + funcName + "[" + coeffSize + "]" + " * (1 - " + coeffSum + ");\n";
   } else if (normalize) {
      code += sum + " /= " + coeffSum + ";\n";
   }
   addCode(code);

   return sum;
}

} // namespace

void codegenImpl(RooFit::Detail::RooFixedProdPdf &arg, CodegenContext &ctx)
{
   if (arg.isRearranged()) {
      ctx.addResult(&arg, ctx.buildCall(mathFunc("ratio"), *arg.rearrangedNum(), *arg.rearrangedDen()));
      return;
   }

   // If the product is gated by a channel indicator (like the mixture terms
   // of a compiled simultaneous pdf), emit a ternary expression, so that the
   // other factors are not evaluated for the events of the other channels
   // (to the extent that their results are inline expressions and not
   // eagerly-computed code-body variables).
   RooArgList const &parts = *arg.partList();
   RooAbsArg *indicator = nullptr;
   for (RooAbsArg *part : parts) {
      if (dynamic_cast<RooFit::Detail::RooChannelIndicatorPdf *>(part)) {
         indicator = part;
         break;
      }
   }
   if (indicator) {
      // Inside the per-channel functions of a mixture likelihood, the
      // indicator results are folded to constants (see
      // tryCodegenMixtureChannels()): the terms of the foreign channels
      // vanish without emitting any of their code, and the own channel
      // drops the redundant gate.
      std::string indicatorCode = ctx.getResult(*indicator);
      if (indicatorCode == "0.0") {
         // Record the plain literal, not a saved temporary, so that clients
         // like the mixture sum can fold this term away in turn.
         ctx.addResult(arg.GetName(), "0.0");
         return;
      }
      RooArgList others;
      for (RooAbsArg *part : parts) {
         if (part != indicator) {
            others.add(*part);
         }
      }
      std::string othersCode =
         others.size() == 1 ? ctx.getResult(others[0]) : ctx.buildCall(mathFunc("product"), others, others.size());
      if (indicatorCode == "1.0") {
         ctx.addResult(&arg, othersCode);
         return;
      }
      ctx.addResult(&arg, "(" + indicatorCode + " != 0.0 ? " + othersCode + " : 0.0)");
      return;
   }

   ctx.addResult(&arg, ctx.buildCall(mathFunc("product"), parts, parts.size()));
}

void codegenImpl(ParamHistFunc &arg, CodegenContext &ctx)
{
   std::string const &idx = arg.dataHist().calculateTreeIndexForCodeSquash(ctx, arg.dataVars(), true);
   std::string const &paramNames = ctx.buildArg(arg.paramList());

   ctx.addResult(&arg, paramNames + "[" + idx + "]");
}

void codegenImpl(PiecewiseInterpolation &arg, CodegenContext &ctx)
{
   auto const &interpCodes = arg.interpolationCodes();

   std::size_t n = interpCodes.size();

   std::string resName = "total_" + ctx.getTmpVarName();
   for (std::size_t i = 0; i < n; ++i) {
      if (interpCodes[i] != interpCodes[0]) {
         oocoutE(&arg, InputArguments)
            << "FlexibleInterpVar::evaluate ERROR:  Code Squashing AD does not yet support having "
               "different interpolation codes for the same class object "
            << std::endl;
      }
   }

   // The PiecewiseInterpolation class is used in the context of HistFactory
   // models, where is is always used the same way: all RooAbsReals in _lowSet,
   // _histSet, and also nominal are 1D RooHistFuncs with with same structure.
   //
   // Therefore, we can make a big optimization: we get the bin index only once
   // here in the generated code for PiecewiseInterpolation. Then, we also
   // rearrange the histogram data in such a way that we can always pass the
   // same arrays to the free function that implements the interpolation, just
   // with a dynamic offset calculated from the bin index.
   RooDataHist const &nomHist = dynamic_cast<RooHistFunc const &>(*arg.nominalHist()).dataHist();
   int nBins = nomHist.numEntries();
   std::vector<double> valsNominal;
   std::vector<double> valsLow;
   std::vector<double> valsHigh;
   valsNominal.reserve(nBins);
   for (int i = 0; i < nBins; ++i) {
      valsNominal.push_back(nomHist.weight(i));
   }
   for (int i = 0; i < nBins; ++i) {
      for (std::size_t iParam = 0; iParam < n; ++iParam) {
         valsLow.push_back(dynamic_cast<RooHistFunc const &>(arg.lowList()[iParam]).dataHist().weight(i));
         valsHigh.push_back(dynamic_cast<RooHistFunc const &>(arg.highList()[iParam]).dataHist().weight(i));
      }
   }
   std::string idxName = ctx.getTmpVarName();
   std::string valsNominalStr = ctx.buildArg(valsNominal);
   std::string valsLowStr = ctx.buildArg(valsLow);
   std::string valsHighStr = ctx.buildArg(valsHigh);
   std::string nStr = std::to_string(n);
   std::string code;

   std::string lowName = ctx.getTmpVarName();
   std::string highName = ctx.getTmpVarName();
   std::string nominalName = ctx.getTmpVarName();
   code +=
      "unsigned int " + idxName + " = " +
      nomHist.calculateTreeIndexForCodeSquash(ctx, dynamic_cast<RooHistFunc const &>(*arg.nominalHist()).variables()) +
      ";\n";
   code += "double const* " + lowName + " = " + valsLowStr + " + " + nStr + " * " + idxName + ";\n";
   code += "double const* " + highName + " = " + valsHighStr + " + " + nStr + " * " + idxName + ";\n";
   code += "double " + nominalName + " = *(" + valsNominalStr + " + " + idxName + ");\n";

   std::string funcCall = ctx.buildCall(mathFunc("flexibleInterp"), interpCodes[0], arg.paramList(), n, lowName,
                                        highName, 1.0, nominalName, 0.0);
   code += "double " + resName + " = " + funcCall + ";\n";

   if (arg.positiveDefinite()) {
      code += resName + " = " + resName + " < 0 ? 0 : " + resName + ";\n";
   }

   ctx.addToCodeBody(&arg, code);
   ctx.addResult(&arg, resName);
}

////////////////////////////////////////////////////////////////////////////////
/// This function defines a translation for each RooAbsReal based object that can be used
/// to express the class as simple C++ code. The function adds the code represented by
/// each class as an std::string (that is later concatenated with code strings from translate calls)
/// to form the C++ code that AD tools can understand. Any class that wants to support AD, has to
/// implement this function.
///
/// \param[in] ctx An object to manage auxiliary information for code-squashing. Also takes the
/// code string that this class outputs into the squashed code through the 'addToCodeBody' function.
void codegenImpl(RooAbsArg &arg, CodegenContext &ctx)
{
   std::stringstream errorMsg;
   errorMsg << "Translate function for class \"" << arg.ClassName() << "\" has not yet been implemented.";
   oocoutE(&arg, Minimization) << errorMsg.str() << std::endl;
   return ctx.addResult(&arg, "1.0");
}

void codegenImpl(RooAddPdf &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, realSumPdfTranslateImpl(ctx, arg.pdfList(), arg.coefList(), true));
}

void codegenImpl(RooMultiVarGaussian &arg, CodegenContext &ctx)
{
   auto const &covI = arg.covarianceMatrixInverse();
   std::span<const double> covISpan{covI.GetMatrixArray(), static_cast<size_t>(covI.GetNoElements())};
   ctx.addResult(&arg,
                 ctx.buildCall(mathFunc("multiVarGaussian"), arg.xVec().size(), arg.xVec(), arg.muVec(), covISpan));
}

void codegenImpl(RooMultiPdf &arg, CodegenContext &ctx)
{
   int numPdfs = arg.getNumPdfs();

   // MathFunc call

   // The value of this number should be discussed. Beyound a certain number of
   // indices MathFunc call becomes more efficient.
   if (numPdfs > 2) {
      ctx.addResult(&arg, ctx.buildCall(mathFunc("multipdf"), arg.indexCategory(), arg.getPdfList()));

      std::cout << "MathFunc call used\n";

   } else {

      // Ternary nested expression
      std::string indexExpr = ctx.getResult(arg.indexCategory());

      // int numPdfs = arg.getNumPdfs();
      std::string expr;

      for (int i = 0; i < numPdfs; ++i) {
         RooAbsPdf *pdf = arg.getPdf(i);
         std::string pdfExpr = ctx.getResult(*pdf);

         expr += "(" + indexExpr + " == " + std::to_string(i) + " ? (" + pdfExpr + ") : ";
      }

      expr += "0.0";
      expr += std::string(numPdfs, ')'); // Close all ternary operators

      ctx.addResult(&arg, expr);
      std::cout << "Ternary expression call used \n";
   }
}

void codegenImpl(RooSimultaneous &arg, CodegenContext &ctx)
{
   // A RooSimultaneous appears as a node in the compute graph only when its
   // index category is not an observable (see the "switch mode" in
   // RooSimultaneous::compileForNormSet()): its value is then the one of the
   // component selected by the current category state, like for RooMultiPdf.
   // With an observable index category, the likelihood is decomposed into
   // per-channel terms and the RooSimultaneous itself is never translated.
   if (!arg.indexCat().isFundamental()) {
      std::stringstream errorMsg;
      errorMsg << "RooSimultaneous \"" << arg.GetName()
               << "\" with a derived, non-observable index category can't be translated.";
      oocoutE(&arg, Minimization) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str());
   }

   std::string const &indexExpr = ctx.getResult(arg.indexCat());

   // Nested ternary expression that selects the pdf matching the category
   // state, keyed on the state index numbers.
   std::string expr;
   std::size_t numStates = 0;
   for (auto const &nameIdx : arg.indexCat()) {
      RooAbsPdf *pdf = arg.getPdf(nameIdx.first.c_str());
      if (!pdf) {
         continue;
      }
      expr += "(" + indexExpr + " == " + std::to_string(nameIdx.second) + " ? (" + ctx.getResult(*pdf) + ") : ";
      ++numStates;
   }
   expr += "0.0" + std::string(numStates, ')');

   ctx.addResult(&arg, expr);
}

// RooCategory index added.
void codegenImpl(RooCategory &arg, CodegenContext &ctx)
{
   int idx = ctx.observableIndexOf(arg);
   if (idx < 0) {

      idx = 1;
      ctx.addVecObs(arg.GetName(), idx);
   }

   std::string result = std::to_string(arg.getCurrentIndex());
   ctx.addResult(&arg, result);
}

void codegenImpl(RooAddition &arg, CodegenContext &ctx)
{
   if (arg.list().empty()) {
      ctx.addResult(&arg, "0.0");
   }
   std::string result;
   if (arg.list().size() > 1)
      result += "(";

   std::size_t i = 0;
   for (auto *component : static_range_cast<RooAbsReal *>(arg.list())) {

      if (!dynamic_cast<RooFit::Detail::RooNLLVarNew *>(component) || arg.list().size() == 1) {
         result += ctx.getResult(*component);
         ++i;
         if (i < arg.list().size())
            result += '+';
         continue;
      }
      result += ctx.buildFunction(*component, ctx.dependsOnData()) + "(params, obs, xlArr)";
      ++i;
      if (i < arg.list().size())
         result += '+';
   }
   if (arg.list().size() > 1)
      result += ')';
   ctx.addResult(&arg, result);
}

void codegenImpl(RooBernstein &arg, CodegenContext &ctx)
{
   arg.fillBuffer();
   ctx.addResult(&arg, ctx.buildCall(mathFunc("bernstein"), arg.x(), arg.xmin(), arg.xmax(), arg.coefList(),
                                     arg.coefList().size()));
}

void codegenImpl(RooBifurGauss &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg,
                 ctx.buildCall(mathFunc("bifurGauss"), arg.getX(), arg.getMean(), arg.getSigmaL(), arg.getSigmaR()));
}

void codegenImpl(RooCBShape &arg, CodegenContext &ctx)
{
   ctx.addResult(
      &arg, ctx.buildCall(mathFunc("cbShape"), arg.getM(), arg.getM0(), arg.getSigma(), arg.getAlpha(), arg.getN()));
}

void codegenImpl(RooChebychev &arg, CodegenContext &ctx)
{
   // first bring the range of the variable _x to the normalised range [-1, 1]
   // calculate sum_k c_k T_k(x) where x is given in the normalised range,
   // c_0 = 1, and the higher coefficients are given in _coefList
   double xmax = static_cast<RooAbsRealLValue const &>(arg.x()).getMax(arg.refRangeName());
   double xmin = static_cast<RooAbsRealLValue const &>(arg.x()).getMin(arg.refRangeName());

   ctx.addResult(&arg,
                 ctx.buildCall(mathFunc("chebychev"), arg.coefList(), arg.coefList().size(), arg.x(), xmin, xmax));
}

void codegenImpl(RooConstVar &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, doubleToString(arg.getVal()));
}

void codegenImpl(RooConstraintSum &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, "-" + sumOfLogs(arg, arg.list(), ctx));
}

// Generate RooFit codegen wrappers for RooFunctorBinding and similar objects,
// emitting both the primal function call and its gradient pullback for
// Clad-based AD.
template <class RooArg_t>
void functorCodegenImpl(RooArg_t &arg, RooArgList const &variables, CodegenContext &ctx)
{
   constexpr bool is1D =
      std::is_same_v<RooArg_t, RooFunctor1DBinding> || std::is_same_v<RooArg_t, RooFunctor1DPdfBinding>;
   using GradFunc_t =
      std::conditional_t<is1D, ROOT::Math::IGradientFunctionOneDim, ROOT::Math::IGradientFunctionMultiDim>;

   // The generated code calls the gradient interface, so it needs the address of that subobject. The bindings only
   // store a pointer to the function interface, which is a virtual base of the gradient interface: the two addresses
   // differ in general, for example with the MSVC ABI, which places virtual bases at the end of the object. Only a
   // dynamic_cast can get from one to the other.
   auto *gradFunc = arg.function()->HasGradient() ? dynamic_cast<GradFunc_t const *>(arg.function()) : nullptr;
   if (!gradFunc) {
      std::stringstream errorMsg;
      errorMsg << "Functor wrapped by \"" << arg.GetName() << "\" doesn't provide a gradient function."
               << " RooFit codegen is therefore not supported.";
      oocoutE(&arg, InputArguments) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str());
   }

   std::string funcAddrStr = TString::Format("0x%zx", reinterpret_cast<std::size_t>(gradFunc)).Data();
   std::string wrapperName = "roo_functor_" + funcAddrStr;

   static std::unordered_set<std::string> wrapperNames;

   if (wrapperNames.find(wrapperName) == wrapperNames.end()) {

      wrapperNames.insert(wrapperName);

      std::string pullbackName = wrapperName + "_pullback";
      std::string nStr = std::to_string(std::size(variables));

      std::string type = is1D ? "::ROOT::Math::IGradientFunctionOneDim" : "::ROOT::Math::IGradientFunctionMultiDim";

      std::string funcAddrCasted = "reinterpret_cast<" + type + " const *>(" + funcAddrStr + ")";

      std::string code;

      code += "double " + wrapperName +
              "(double const *x) {\n"
              "   return " +
              funcAddrCasted +
              "->operator()(x);\n"
              "}\n\n"
              "namespace clad::custom_derivatives {\n\n"
              "void " +
              pullbackName +
              "(double const* x, double d_y, double *d_x) {\n"
              "   double output[" +
              nStr +
              "]{};\n"
              "   " +
              funcAddrCasted +
              "->Gradient(x, output);\n"
              "   for (int i = 0; i < " +
              nStr +
              "; ++i) {\n"
              "      d_x[i] += output[i] * d_y;\n"
              "   }\n"
              "}\n"
              "} // namespace clad::custom_derivatives\n";

      gInterpreter->Declare(code.c_str());
   }

   ctx.addResult(&arg, ctx.buildCall(wrapperName, variables));
}

void codegenImpl(RooFunctor1DBinding &arg, CodegenContext &ctx)
{
   functorCodegenImpl(arg, arg.variable(), ctx);
}

void codegenImpl(RooFunctor1DPdfBinding &arg, CodegenContext &ctx)
{
   functorCodegenImpl(arg, arg.variable(), ctx);
}

void codegenImpl(RooFunctorBinding &arg, CodegenContext &ctx)
{
   functorCodegenImpl(arg, arg.variables(), ctx);
}

void codegenImpl(RooFunctorPdfBinding &arg, CodegenContext &ctx)
{
   functorCodegenImpl(arg, arg.variables(), ctx);
}

void codegenImpl(RooGamma &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, ctx.buildCall("TMath::GammaDist", arg.getX(), arg.getGamma(), arg.getMu(), arg.getBeta()));
}

void codegenImpl(RooFormulaVar &arg, CodegenContext &ctx)
{
   arg.getVal(); // to trigger the creation of the TFormula
   std::string funcName = arg.getUniqueFuncName();
   ctx.collectFunction(funcName);
   // We have to force the array type to be "double" because that's what the
   // declared function wrapped by the TFormula expects.
   auto inputVar = ctx.buildArg(arg.dependents(), /*arrayType=*/"double");
   ctx.addResult(&arg, funcName + "(" + inputVar + ")");
}

void codegenImpl(RooEffProd &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, ctx.buildCall(mathFunc("effProd"), arg.eff(), arg.pdf()));
}

void codegenImpl(RooEfficiency &arg, CodegenContext &ctx)
{
   RooAbsCategory const &cat = arg.cat();
   int sigCatIndex = cat.lookupIndex(arg.sigCatName());
   ctx.addResult(&arg, ctx.buildCall(mathFunc("efficiency"), arg.effFunc(), cat, sigCatIndex));
}

void codegenImpl(RooExponential &arg, CodegenContext &ctx)
{
   // Build a call to the stateless exponential defined later.
   std::string coef;
   if (arg.negateCoefficient()) {
      coef += "-";
   }
   coef += ctx.getResult(arg.coefficient());
   ctx.addResult(&arg, "std::exp(" + coef + " * " + ctx.getResult(arg.variable()) + ")");
}

void codegenImpl(RooExtendPdf &arg, CodegenContext &ctx)
{
   // Use the result of the underlying pdf.
   ctx.addResult(&arg, ctx.getResult(arg.pdf()));
}

void codegenImpl(RooGaussian &arg, CodegenContext &ctx)
{
   // Build a call to the stateless gaussian defined later.
   ctx.addResult(&arg, ctx.buildCall(mathFunc("gaussian"), arg.getX(), arg.getMean(), arg.getSigma()));
}

void codegenImpl(RooGenericPdf &arg, CodegenContext &ctx)
{
   arg.getVal(); // to trigger the creation of the TFormula
   std::string funcName = arg.getUniqueFuncName();
   ctx.collectFunction(funcName);
   // We have to force the array type to be "double" because that's what the
   // declared function wrapped by the TFormula expects.
   auto inputVar = ctx.buildArg(arg.dependents(), /*arrayType=*/"double");
   ctx.addResult(&arg, funcName + "(" + inputVar + ")");
}

void codegenImpl(RooHistFunc &arg, CodegenContext &ctx)
{
   rooHistTranslateImpl(arg, ctx, arg.getInterpolationOrder(), arg.dataHist(), arg.variables(), false,
                        arg.getCdfBoundaries());
}

void codegenImpl(RooHistPdf &arg, CodegenContext &ctx)
{
   rooHistTranslateImpl(arg, ctx, arg.getInterpolationOrder(), arg.dataHist(), arg.variables(), !arg.haveUnitNorm(),
                        arg.getCdfBoundaries());
}

void codegenImpl(RooLandau &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, ctx.buildCall(mathFunc("landau"), arg.getX(), arg.getMean(), arg.getSigma()));
}

void codegenImpl(RooLognormal &arg, CodegenContext &ctx)
{
   std::string funcName = arg.useStandardParametrization() ? "logNormalStandard" : "logNormal";
   ctx.addResult(&arg, ctx.buildCall(mathFunc(funcName), arg.getX(), arg.getShapeK(), arg.getMedian()));
}

namespace {

void codegenChi2(RooFit::Detail::RooNLLVarNew &arg, CodegenContext &ctx)
{
   using FuncMode = RooFit::Detail::RooNLLVarNew::FuncMode;

   std::string resName = RooFit::Detail::makeValidVarName(arg.GetName()) + "Result";
   ctx.addResult(&arg, resName);
   ctx.addToGlobalScope("double " + resName + " = 0.0;\n");

   // DataError::None means "no errors": every bin contributes zero.
   if (arg.chi2ErrorType() == RooDataHist::None) {
      return;
   }

   // Compute the per-bin normalization factor (constant with respect to the
   // loop).
   std::string normFactor;
   if (arg.funcMode() == FuncMode::Function) {
      normFactor = "1.0";
   } else if (arg.funcMode() == FuncMode::ExtendedPdf) {
      normFactor = ctx.getResult(*arg.expectedEvents());
   } else { // Pdf
      std::string weightSumName = RooFit::Detail::makeValidVarName(arg.GetName()) + "WeightSum";
      ctx.addToGlobalScope("double " + weightSumName + " = 0.0;\n");
      {
         auto scope = ctx.beginLoop(&arg);
         ctx.addToCodeBody(weightSumName + " += " + ctx.getResult(arg.weightVar()) + ";\n");
      }
      normFactor = weightSumName;
   }

   auto scope = ctx.beginLoop(&arg);
   const std::string mu =
      "(" + ctx.getResult(arg.func()) + " * " + ctx.getResult(*arg.binVolumes()) + " * " + normFactor + ")";

   std::string term;
   switch (arg.chi2ErrorType()) {
   case RooDataHist::Expected: term = ctx.buildCall(mathFunc("chi2Expected"), mu, arg.weightVar()); break;
   case RooDataHist::SumW2:
      term = ctx.buildCall(mathFunc("chi2Symmetric"), mu, arg.weightVar(), arg.weightSquaredVar());
      break;
   case RooDataHist::Poisson:
      term = ctx.buildCall(mathFunc("chi2Asymmetric"), mu, arg.weightVar(), *arg.weightErrLo(), *arg.weightErrHi());
      break;
   default: break;
   }
   ctx.addToCodeBody(&arg, resName + " += " + term + ";");
}

/// Emit the likelihood of a compiled simultaneous mixture as one generated
/// function per channel, each looping only over the contiguous block of rows
/// that belongs to its channel. A single flat event loop over the gated sum
/// would put every channel's code into one loop body, and the AD tooling
/// pays superlinearly for that shape: the source transformation and the
/// machine code generation scale with the size of a single function, and the
/// reverse pass tapes every channel's code for every row. The per-channel
/// functions restore the shape of separate per-channel likelihoods. Returns
/// false if the pdf is not a mixture of indicator-gated terms, in which case
/// the caller emits the generic flat event loop.
bool tryCodegenMixtureChannels(RooFit::Detail::RooNLLVarNew &arg, CodegenContext &ctx, std::string const &resName)
{
   using RooFit::Detail::RooChannelIndicatorPdf;

   auto *mixture = dynamic_cast<RooRealSumPdf const *>(&arg.func());
   if (!mixture) {
      return false;
   }
   RooArgList const &funcList = mixture->funcList();
   if (funcList.empty() || funcList.size() != mixture->coefList().size()) {
      return false;
   }

   struct Channel {
      RooChannelIndicatorPdf *indicator;
      bool binnedL;
   };
   std::vector<Channel> channels;
   channels.reserve(funcList.size());

   for (RooAbsArg *func : funcList) {
      RooAbsCollection const *parts = nullptr;
      if (auto *prodPdf = dynamic_cast<RooFit::Detail::RooFixedProdPdf *>(func)) {
         parts = prodPdf->partList();
      } else if (auto *prod = dynamic_cast<RooProduct *>(func)) {
         parts = &prod->realComponents();
      }
      if (!parts) {
         return false;
      }
      RooChannelIndicatorPdf *indicator = nullptr;
      for (RooAbsArg *part : *parts) {
         if (auto *cand = dynamic_cast<RooChannelIndicatorPdf *>(part)) {
            if (indicator) {
               return false;
            }
            indicator = cand;
         }
      }
      if (!indicator) {
         return false;
      }
      // The row ranges are found by scanning the index columns, so they must
      // be vector observables with known slots in the observable array.
      for (RooAbsArg *indexVar : indicator->indexVars()) {
         if (ctx.observableIndexOf(*indexVar) < 0) {
            return false;
         }
      }
      const bool binnedL = arg.binnedL() || (arg.binnedRowsMask() && arg.binnedRowsMask()->dependsOn(*indicator));
      channels.push_back({indicator, binnedL});
   }

   for (std::size_t iChannel = 0; iChannel < channels.size(); ++iChannel) {
      Channel const &channel = channels[iChannel];
      std::string funcName = ctx.buildFunction(
         [&](CodegenContext &fnCtx) {
            // Only rows of this channel are visited: fold the channel
            // indicators to constants, so that the gated terms of the
            // foreign channels drop out of this function entirely (see the
            // RooFixedProdPdf and RooProduct codegen implementations).
            for (std::size_t k = 0; k < channels.size(); ++k) {
               fnCtx.addResult(channels[k].indicator->GetName(), k == iChannel ? "1.0" : "0.0");
            }

            // Find the contiguous row block of this channel by scanning its
            // index columns. The ranges depend on the dataset, which can be
            // exchanged without regenerating the code, so they cannot be
            // baked in as generation-time constants.
            RooArgList const &indexVars = channel.indicator->indexVars();
            std::vector<int> const &states = channel.indicator->states();
            std::string iVar = fnCtx.getTmpVarName();
            std::string rowCond;
            std::string sizeExpr;
            for (std::size_t j = 0; j < states.size(); ++j) {
               const int slot = fnCtx.observableIndexOf(indexVars[j]);
               std::string access = "obs[static_cast<int>(obs[" + std::to_string(2 * slot) + "]) + " + iVar + "]";
               if (!rowCond.empty()) {
                  rowCond += " && ";
               }
               rowCond += "std::abs(" + access + " - " + std::to_string(states[j]) + ".0) < 0.5";
               if (sizeExpr.empty()) {
                  sizeExpr = "obs[" + std::to_string(2 * slot + 1) + "]";
               }
            }

            std::string beginVar = fnCtx.getTmpVarName();
            std::string endVar = fnCtx.getTmpVarName();
            std::stringstream scan;
            scan << "int " << beginVar << " = -1;\n"
                 << "int " << endVar << " = 0;\n"
                 << "for (int " << iVar << " = 0; " << iVar << " < " << sizeExpr << "; " << iVar << "++) {\n"
                 << "   if (" << rowCond << ") { if (" << beginVar << " < 0) " << beginVar << " = " << iVar << "; "
                 << endVar << " = " << iVar << " + 1; }\n"
                 << "}\n"
                 << "if (" << beginVar << " < 0) " << beginVar << " = 0;\n";
            fnCtx.addToCodeBody(scan.str());

            std::string partialSum = fnCtx.getTmpVarName();
            fnCtx.addToCodeBody("double " + partialSum + " = 0.0;\n");
            {
               auto scope = fnCtx.beginLoop(&arg, beginVar, endVar);
               std::string term = channel.binnedL ? fnCtx.buildCall(mathFunc("nll"), arg.func(), arg.weightVar(), 0)
                                                  : "-(" + fnCtx.getResult(arg.weightVar()) + ") * std::log(" +
                                                       fnCtx.getResult(arg.func()) + ")";
               if (arg.mixedBinnedL() && !channel.binnedL) {
                  // Zero-weight rows are retained in mixed mode for the sake
                  // of the binned channels; skip them here like the CPU
                  // reduction does, because the density can vanish on such
                  // rows and 0 * log(0) would poison the sum.
                  term = "(" + fnCtx.getResult(arg.weightVar()) + " == 0.0 ? 0.0 : (" + term + "))";
               }
               fnCtx.addToCodeBody(&arg, partialSum + " += " + term + ";");
            }
            return partialSum;
         },
         ctx.dependsOnData());
      ctx.addToCodeBody(resName + " += " + funcName + "(params, obs, xlArr);\n");
   }
   return true;
}

} // namespace

void codegenImpl(RooFit::Detail::RooNLLVarNew &arg, CodegenContext &ctx)
{
   if (arg.statistic() == RooFit::Detail::RooNLLVarNew::Statistic::Chi2) {
      return codegenChi2(arg, ctx);
   }

   if (arg.binnedL() && !arg.func().getAttribute("BinnedLikelihoodActiveYields")) {
      std::stringstream errorMsg;
      errorMsg << "codegen: binned likelihood optimization is only supported when raw pdf "
                  "values can be interpreted as yields."
               << " This is not the case for HistFactory models written with ROOT versions before 6.26.00";
      oocoutE(&arg, InputArguments) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str());
   }

   std::string weightSumName = RooFit::Detail::makeValidVarName(arg.GetName()) + "WeightSum";
   std::string resName = RooFit::Detail::makeValidVarName(arg.GetName()) + "Result";
   ctx.addResult(&arg, resName);
   ctx.addToGlobalScope("double " + weightSumName + " = 0.0;\n");
   ctx.addToGlobalScope("double " + resName + " = 0.0;\n");

   const bool needWeightSum = arg.expectedEvents() || arg.simCount() > 1;

   if (needWeightSum) {
      auto scope = ctx.beginLoop(&arg);
      ctx.addToCodeBody(weightSumName + " += " + ctx.getResult(arg.weightVar()) + ";\n");
   }
   if (arg.simCount() > 1) {
      std::string simCountStr = std::to_string(static_cast<double>(arg.simCount()));
      ctx.addToCodeBody(resName + " += " + weightSumName + " * std::log(" + simCountStr + ");\n");
   }

   // Begin loop scope for the observables and weight variable. If the weight
   // is a scalar, the context will ignore it for the loop scope. The closing
   // brackets of the loop is written at the end of the scopes lifetime.
   if (!tryCodegenMixtureChannels(arg, ctx, resName)) {
      auto scope = ctx.beginLoop(&arg);
      if (arg.mixedBinnedL()) {
         // Mixed binned/unbinned simultaneous mixture: the mask selects the
         // rows of the binned channels, which contribute Poisson terms with
         // the pdf values as yields; the other rows contribute unbinned
         // likelihood terms. Zero-weight rows of the unbinned channels are
         // skipped like in the CPU reduction: on a retained zero-weight row
         // the density can be zero, and 0 * log(0) would poison the sum. The
         // log stays inside the ternary; getLogResult() would compute it on
         // every row.
         std::string mask = ctx.getResult(*arg.binnedRowsMask());
         std::string weight = ctx.getResult(arg.weightVar());
         std::string binnedTerm = ctx.buildCall(mathFunc("nll"), arg.func(), arg.weightVar(), 0);
         std::string unbinnedTerm = "-(" + weight + ") * std::log(" + ctx.getResult(arg.func()) + ")";
         ctx.addToCodeBody(&arg, resName + " += (" + mask + " > 0.5 ? (" + binnedTerm + ") : (" + weight +
                                    " == 0.0 ? 0.0 : (" + unbinnedTerm + ")));");
      } else {
         // The unbinned likelihood takes the logarithm of the pdf directly, so
         // that e.g. products of many factors don't underflow.
         std::string term = arg.binnedL()
                               ? ctx.buildCall(mathFunc("nll"), arg.func(), arg.weightVar(), 0)
                               : "-(" + ctx.getResult(arg.weightVar()) + ") * " + ctx.getLogResult(arg.func());
         ctx.addToCodeBody(&arg, resName + " += " + term + ";");
      }
   }
   if (arg.expectedEvents()) {
      std::string expected = ctx.getResult(*arg.expectedEvents());
      if (arg.mixedBinnedL() || arg.expectedEventsFolded()) {
         // The unbinned rows of a gated-sum mixture carry the
         // -weight * log(expectedChannelYield * density) terms, so only the
         // summed expected events of the extendable channels remain (see
         // RooNLLVarNew::doEvalMixed() and the folded extended term in
         // RooNLLVarNew::doEval()).
         ctx.addToCodeBody(resName + " += " + expected + ";\n");
      } else {
         ctx.addToCodeBody(resName + " += " + expected + " - " + weightSumName + " * std::log(" + expected + ");\n");
      }
   }
}

void codegenImpl(RooFit::Detail::RooNormalizedPdf &arg, CodegenContext &ctx)
{
   // For now just return function/normalization integral.
   ctx.addResult(&arg, ctx.getResult(arg.pdf()) + "/" + ctx.getResult(arg.normIntegral()));
}

std::string codegenLogImpl(RooAbsArg &arg, CodegenContext &ctx)
{
   return "std::log(" + ctx.getResult(arg) + ")";
}

std::string codegenLogImpl(RooFit::Detail::RooFixedProdPdf &arg, CodegenContext &ctx)
{
   if (arg.isRearranged()) {
      return codegenLogImpl(static_cast<RooAbsArg &>(arg), ctx);
   }
   return sumOfLogs(arg, *arg.partList(), ctx);
}

std::string codegenLogImpl(RooFit::Detail::RooNormalizedPdf &arg, CodegenContext &ctx)
{
   return ctx.getLogResult(arg.pdf()) + " - " + ctx.getLogResult(arg.normIntegral());
}

std::string codegenLogImpl(RooGaussian &arg, CodegenContext &ctx)
{
   return ctx.buildCall(mathFunc("logGaussian"), arg.getX(), arg.getMean(), arg.getSigma());
}

void codegenImpl(RooFit::Detail::RooChannelWeightSum &arg, CodegenContext &ctx)
{
   // The weight sum needs its own loop over all events, which must not be
   // emitted at the point of use: that can lie inside the event loop of the
   // likelihood, where a nested accumulation would re-run per event.
   // Generate a separate function instead, and cache its value once in the
   // outermost scope of the calling function. The thread-local marker
   // distinguishes the outer request from the recursive one that
   // buildFunction() makes to generate the body of the separate function.
   static thread_local RooAbsArg const *generatingBody = nullptr;
   std::string resName = RooFit::Detail::makeValidVarName(arg.GetName()) + "Result";
   if (generatingBody != &arg) {
      generatingBody = &arg;
      struct MarkerGuard {
         RooAbsArg const *&marker;
         ~MarkerGuard() { marker = nullptr; }
      } guard{generatingBody};
      std::string funcName = ctx.buildFunction(arg, ctx.dependsOnData());
      ctx.addToGlobalScope("const double " + resName + " = " + funcName + "(params, obs, xlArr);\n");
      ctx.addResult(&arg, resName);
      return;
   }
   // Body of the separate function: sum of the data weights over the rows
   // selected by the channel indicator mask.
   ctx.addResult(&arg, resName);
   ctx.addToGlobalScope("double " + resName + " = 0.0;\n");
   {
      auto scope = ctx.beginLoop(&arg);
      ctx.addToCodeBody(resName + " += " + ctx.getResult(arg.mask()) + " * " + ctx.getResult(arg.weightVar()) + ";\n");
   }
}

void codegenImpl(RooFit::Detail::RooChannelIndicatorPdf &arg, CodegenContext &ctx)
{
   std::string conditions;
   for (std::size_t i = 0; i < arg.states().size(); ++i) {
      if (i > 0) {
         conditions += " && ";
      }
      conditions += "std::abs(" + ctx.getResult(static_cast<RooAbsReal const &>(arg.indexVars()[i])) + " - " +
                    std::to_string(arg.states()[i]) + ".0) < 0.5";
   }
   ctx.addResult(&arg, "(" + conditions + " ? 1.0 : 0.0)");
}

std::string codegenIntegralImpl(RooFit::Detail::RooChannelIndicatorPdf &arg, int code, const char * /*rangeName*/,
                                CodegenContext &ctx)
{
   // Integrated index variables contribute an exact factor of one with
   // respect to the counting measure on the channel index; the others keep
   // their indicator factor.
   const int mask = code - 1;
   std::string conditions;
   for (std::size_t i = 0; i < arg.states().size(); ++i) {
      if (mask & (1 << i)) {
         continue;
      }
      if (!conditions.empty()) {
         conditions += " && ";
      }
      conditions += "std::abs(" + ctx.getResult(static_cast<RooAbsReal const &>(arg.indexVars()[i])) + " - " +
                    std::to_string(arg.states()[i]) + ".0) < 0.5";
   }
   if (conditions.empty()) {
      return "1.0";
   }
   return "(" + conditions + " ? 1.0 : 0.0)";
}

// Support for the deprecated RooParamHistFunc, to be removed in ROOT 6.46
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4996)
#else
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
void codegenImpl(RooParamHistFunc &arg, CodegenContext &ctx)
{
   std::string const &idx = arg.dataHist().calculateTreeIndexForCodeSquash(ctx, arg.xList());
   std::string arrName = ctx.buildArg(arg.paramList());
   std::stringstream result;
   result << arrName << "[" << idx << "]";
   if (arg.relParam()) {
      // get weight[idx] * binv[idx]. Here we get the bin volume for the first element as we assume the distribution to
      // be binned uniformly.
      double binV = arg.dataHist().binVolume(0);
      std::string weightArr = arg.dataHist().declWeightArrayForCodeSquash(ctx, false);
      result << " * *(" << weightArr << " + " << idx + ") * " << doubleToString(binV);
   }
   ctx.addResult(&arg, result.str());
}
#ifdef _MSC_VER
#pragma warning(pop)
#else
#pragma GCC diagnostic pop
#endif

void codegenImpl(RooPoisson &arg, CodegenContext &ctx)
{
   std::string xName = ctx.getResult(arg.getX());
   if (!arg.getNoRounding())
      xName = "std::floor(" + xName + ")";

   ctx.addResult(&arg, ctx.buildCall(mathFunc("poisson"), xName, arg.getMean()));
}

void codegenImpl(RooPolyVar &arg, CodegenContext &ctx)
{
   const unsigned sz = arg.coefList().size();
   if (!sz) {
      ctx.addResult(&arg, std::to_string(arg.lowestOrder() ? 1. : 0.));
      return;
   }

   ctx.addResult(&arg, ctx.buildCall(mathFunc("polynomial"), arg.coefList(), sz, arg.lowestOrder(), arg.x()));
}

void codegenImpl(RooPolynomial &arg, CodegenContext &ctx)
{
   const unsigned sz = arg.coefList().size();
   if (!sz) {
      ctx.addResult(&arg, std::to_string(arg.lowestOrder() ? 1. : 0.));
      return;
   }

   ctx.addResult(&arg, ctx.buildCall(mathFunc("polynomial<true>"), arg.coefList(), sz, arg.lowestOrder(), arg.x()));
}

void codegenImpl(RooProduct &arg, CodegenContext &ctx)
{
   RooArgList const &comps = arg.realComponents();
   // The binned channel terms of a compiled simultaneous mixture are plain
   // products gated by a channel indicator. Inside the per-channel functions
   // of the mixture likelihood, the indicator results are folded to
   // constants (see tryCodegenMixtureChannels()): fold the product with
   // them, so that the terms of the foreign channels vanish without emitting
   // any of their code.
   RooAbsArg *indicator = nullptr;
   for (RooAbsArg *comp : comps) {
      if (dynamic_cast<RooFit::Detail::RooChannelIndicatorPdf *>(comp)) {
         indicator = comp;
         break;
      }
   }
   if (indicator) {
      std::string indicatorCode = ctx.getResult(*indicator);
      if (indicatorCode == "0.0" || indicatorCode == "1.0") {
         if (indicatorCode == "0.0") {
            // Record the plain literal, not a saved temporary, so that
            // clients like the mixture sum can fold this term away in turn.
            ctx.addResult(arg.GetName(), "0.0");
            return;
         }
         RooArgList others;
         for (RooAbsArg *comp : comps) {
            if (comp != indicator) {
               others.add(*comp);
            }
         }
         std::string othersCode =
            others.size() == 1 ? ctx.getResult(others[0]) : ctx.buildCall(mathFunc("product"), others, others.size());
         ctx.addResult(&arg, othersCode);
         return;
      }
   }
   ctx.addResult(&arg, ctx.buildCall(mathFunc("product"), comps, comps.size()));
}

void codegenImpl(RooRatio &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, ctx.buildCall(mathFunc("ratio"), arg.numerator(), arg.denominator()));
}

namespace {

std::string codegenIntegral(RooAbsReal &arg, int code, const char *rangeName, CodegenContext &ctx)
{
   using Func = std::string (*)(RooAbsReal &, int, const char *, CodegenContext &);

   Func func;

   TClass *tclass = arg.IsA();

   // Cache the overload resolutions
   static std::unordered_map<TClass *, Func> dispatchMap;

   auto found = dispatchMap.find(tclass);

   if (found != dispatchMap.end()) {
      func = found->second;
   } else {
      // Can probably done with CppInterop in the future to avoid string manipulation.
      std::stringstream cmd;
      cmd << "&RooFit::Experimental::CodegenIntegralImplCaller<" << tclass->GetName() << ">::call;";
      func = reinterpret_cast<Func>(gInterpreter->ProcessLine(cmd.str().c_str()));
      dispatchMap[tclass] = func;
   }

   return func(arg, code, rangeName, ctx);
}

} // namespace

void codegenImpl(RooRealIntegral &arg, CodegenContext &ctx)
{
   if (arg.numIntCatVars().empty() && arg.numIntRealVars().empty()) {
      ctx.addResult(&arg, codegenIntegral(const_cast<RooAbsReal &>(arg.integrand()), arg.mode(), arg.intRange(), ctx));
      return;
   }

   if (arg.intVars().size() != 1 || arg.numIntRealVars().size() != 1) {
      std::stringstream errorMsg;
      errorMsg << "Only analytical integrals and 1D numeric integrals are supported for AD for class"
               << arg.integrand().GetName();
      oocoutE(&arg, Minimization) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str().c_str());
   }

   auto &intVar = static_cast<RooAbsRealLValue &>(*arg.numIntRealVars()[0]);

   std::string obsName = ctx.getTmpVarName();
   std::string oldIntVarResult = ctx.getResult(intVar);
   ctx.addResult(&intVar, "obs[0]");

   std::string funcName = ctx.buildFunction(arg.integrand(), {});

   std::stringstream ss;

   ss << "double " << obsName << "[1];\n";

   std::string resName = RooFit::Detail::makeValidVarName(arg.GetName()) + "Result";
   ctx.addResult(&arg, resName);
   ctx.addToGlobalScope("double " + resName + " = 0.0;\n");

   // TODO: once Clad has support for higher-order functions (follow also the
   // Clad issue #637), we could refactor this code into an actual function
   // instead of hardcoding it here as a string.
   ss << "{\n"
      << "   const int n = 1000; // number of sampling points\n"
      << "   double d = " << intVar.getMax(arg.intRange()) << " - " << intVar.getMin(arg.intRange()) << ";\n"
      << "   double eps = d / n;\n"
      << "   #pragma clad checkpoint loop\n"
      << "   for (int i = 0; i < n; ++i) {\n"
      << "      " << obsName << "[0] = " << intVar.getMin(arg.intRange()) << " + eps * i;\n"
      << "      double tmpA = " << funcName << "(params, " << obsName << ", xlArr);\n"
      << "      " << obsName << "[0] = " << intVar.getMin(arg.intRange()) << " + eps * (i + 1);\n"
      << "      double tmpB = " << funcName << "(params, " << obsName << ", xlArr);\n"
      << "      " << resName << " += (tmpA + tmpB) * 0.5 * eps;\n"
      << "   }\n"
      << "}\n";

   ctx.addToGlobalScope(ss.str());

   ctx.addResult(&intVar, oldIntVarResult);
}

void codegenImpl(RooRealSumFunc &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, realSumPdfTranslateImpl(ctx, arg.funcList(), arg.coefList(), false));
}

void codegenImpl(RooRealSumPdf &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, realSumPdfTranslateImpl(ctx, arg.funcList(), arg.coefList(), false));
}

void codegenImpl(RooRealVar &arg, CodegenContext &ctx)
{
   if (!arg.isConstant()) {
      ctx.addResult(&arg, arg.GetName());
   }
   ctx.addResult(&arg, doubleToString(arg.getVal()));
}

void codegenImpl(RooRecursiveFraction &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, ctx.buildCall(mathFunc("recursiveFraction"), arg.variables(), arg.variables().size()));
}

void codegenImpl(RooStats::HistFactory::FlexibleInterpVar &arg, CodegenContext &ctx)
{
   auto const &interpCodes = arg.interpolationCodes();

   unsigned int n = interpCodes.size();

   int interpCode = interpCodes[0];
   // To get consistent codes with the PiecewiseInterpolation
   if (interpCode == 4) {
      interpCode = 5;
   }

   for (unsigned int i = 1; i < n; i++) {
      if (interpCodes[i] != interpCodes[0]) {
         oocoutE(&arg, InputArguments)
            << "FlexibleInterpVar::evaluate ERROR:  Code Squashing AD does not yet support having "
               "different interpolation codes for the same class object "
            << std::endl;
      }
   }

   std::string const &resName = ctx.buildCall(mathFunc("flexibleInterp"), interpCode, arg.variables(), n, arg.low(),
                                              arg.high(), arg.globalBoundary(), arg.nominal(), 1.0);
   ctx.addResult(&arg, resName);
}

void codegenImpl(RooUniform &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, "1.0");
}

void codegenImpl(RooWrapperPdf &arg, CodegenContext &ctx)
{
   ctx.addResult(&arg, ctx.getResult(arg.function()));
}

////////////////////////////////////////////////////////////////////////////////
/// This function defines the analytical integral translation for the class.
///
/// \param[in] code The code that decides the integrands.
/// \param[in] rangeName Name of the normalization range.
/// \param[in] ctx An object to manage auxiliary information for code-squashing.
///
/// \returns The representative code string of the integral for the given object.
std::string codegenIntegralImpl(RooAbsReal &arg, int, const char *, CodegenContext &)
{
   std::stringstream errorMsg;
   errorMsg << "An analytical integral function for class \"" << arg.ClassName() << "\" has not yet been implemented.";
   oocoutE(&arg, Minimization) << errorMsg.str() << std::endl;
   throw std::runtime_error(errorMsg.str().c_str());
}

std::string codegenIntegralImpl(RooBernstein &arg, int, const char *rangeName, CodegenContext &ctx)
{
   arg.fillBuffer(); // to get the right xmin() and xmax()
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.x());
   return ctx.buildCall(mathFunc("bernsteinIntegral"), x.getMin(rangeName), x.getMax(rangeName), arg.xmin(), arg.xmax(),
                        arg.coefList(), arg.coefList().size());
}

std::string codegenIntegralImpl(RooBifurGauss &arg, int code, const char *rangeName, CodegenContext &ctx)
{
   auto &constant = code == 1 ? arg.getMean() : arg.getX();
   auto &integrand = dynamic_cast<RooAbsRealLValue const &>(code == 1 ? arg.getX() : arg.getMean());

   return ctx.buildCall(mathFunc("bifurGaussIntegral"), integrand.getMin(rangeName), integrand.getMax(rangeName),
                        constant, arg.getSigmaL(), arg.getSigmaR());
}

std::string codegenIntegralImpl(RooCBShape &arg, int /*code*/, const char *rangeName, CodegenContext &ctx)
{
   auto &m = dynamic_cast<RooAbsRealLValue const &>(arg.getM());
   return ctx.buildCall(mathFunc("cbShapeIntegral"), m.getMin(rangeName), m.getMax(rangeName), arg.getM0(),
                        arg.getSigma(), arg.getAlpha(), arg.getN());
}

std::string codegenIntegralImpl(RooChebychev &arg, int, const char *rangeName, CodegenContext &ctx)
{
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.x());
   double xmax = x.getMax(arg.refRangeName());
   double xmin = x.getMin(arg.refRangeName());
   unsigned int sz = arg.coefList().size();

   return ctx.buildCall(mathFunc("chebychevIntegral"), arg.coefList(), sz, xmin, xmax, x.getMin(rangeName),
                        x.getMax(rangeName));
}

std::string codegenIntegralImpl(RooEfficiency &, int, const char *, CodegenContext &)
{
   return "1.0";
}

std::string codegenIntegralImpl(RooExponential &arg, int code, const char *rangeName, CodegenContext &ctx)
{
   bool isOverX = code == 1;

   std::string constant;
   if (arg.negateCoefficient() && isOverX) {
      constant += "-";
   }
   constant += ctx.getResult(isOverX ? arg.coefficient() : arg.variable());

   auto &integrand = dynamic_cast<RooAbsRealLValue const &>(isOverX ? arg.variable() : arg.coefficient());

   double min = integrand.getMin(rangeName);
   double max = integrand.getMax(rangeName);

   if (!isOverX && arg.negateCoefficient()) {
      std::swap(min, max);
      min = -min;
      max = -max;
   }

   return ctx.buildCall(mathFunc("exponentialIntegral"), min, max, constant);
}

std::string codegenIntegralImpl(RooGamma &arg, int, const char *rangeName, CodegenContext &ctx)
{
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.getX());
   const std::string a =
      ctx.buildCall("ROOT::Math::gamma_cdf", x.getMax(rangeName), arg.getGamma(), arg.getBeta(), arg.getMu());
   const std::string b =
      ctx.buildCall("ROOT::Math::gamma_cdf", x.getMin(rangeName), arg.getGamma(), arg.getBeta(), arg.getMu());
   return a + " - " + b;
}

std::string codegenIntegralImpl(RooGaussian &arg, int code, const char *rangeName, CodegenContext &ctx)
{
   auto &constant = code == 1 ? arg.getMean() : arg.getX();
   auto &integrand = dynamic_cast<RooAbsRealLValue const &>(code == 1 ? arg.getX() : arg.getMean());

   return ctx.buildCall(mathFunc("gaussianIntegral"), integrand.getMin(rangeName), integrand.getMax(rangeName),
                        constant, arg.getSigma());
}

namespace {

std::string rooHistIntegralTranslateImpl(int code, RooAbsArg const &arg, RooDataHist const &dataHist,
                                         const RooArgSet &obs, bool histFuncMode)
{
   if (((2 << obs.size()) - 1) != code) {
      oocoutE(&arg, InputArguments) << "RooHistPdf::integral(" << arg.GetName()
                                    << ") ERROR: AD currently only supports integrating over all histogram observables."
                                    << std::endl;
      return "";
   }
   return doubleToString(dataHist.sum(histFuncMode));
}

} // namespace

std::string codegenIntegralImpl(RooHistFunc &arg, int code, const char *, CodegenContext &)
{
   return rooHistIntegralTranslateImpl(code, arg, arg.dataHist(), arg.variables(), true);
}

std::string codegenIntegralImpl(RooHistPdf &arg, int code, const char *, CodegenContext &)
{
   return rooHistIntegralTranslateImpl(code, arg, arg.dataHist(), arg.variables(), false);
}

std::string codegenIntegralImpl(RooLandau &arg, int, const char *rangeName, CodegenContext &ctx)
{
   // Don't do anything with "code". It can only be "1" anyway (see
   // implementation of getAnalyticalIntegral).
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.getX());
   const std::string a = ctx.buildCall("ROOT::Math::landau_cdf", x.getMax(rangeName), arg.getSigma(), arg.getMean());
   const std::string b = ctx.buildCall("ROOT::Math::landau_cdf", x.getMin(rangeName), arg.getSigma(), arg.getMean());
   return ctx.getResult(arg.getSigma()) + " * " + "(" + a + " - " + b + ")";
}

std::string codegenIntegralImpl(RooLognormal &arg, int, const char *rangeName, CodegenContext &ctx)
{
   std::string funcName = arg.useStandardParametrization() ? "logNormalIntegralStandard" : "logNormalIntegral";
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.getX());
   return ctx.buildCall(mathFunc(funcName), x.getMin(rangeName), x.getMax(rangeName), arg.getMedian(), arg.getShapeK());
}

std::string codegenIntegralImpl(RooMultiVarGaussian &arg, int code, const char *rangeName, CodegenContext &)
{
   if (code != -1) {
      std::stringstream errorMsg;
      errorMsg << "Partial integrals over RooMultiVarGaussian are not supported.";
      oocoutE(&arg, Minimization) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str().c_str());
   }

   return doubleToString(arg.analyticalIntegral(code, rangeName));
}

void codegenImpl(RooONNXFunc &arg, CodegenContext &ctx)
{
   std::stringstream ss;
   ss << arg.outerWrapperName() << "(";
   for (std::size_t i = 0; i < arg.nInputTensors(); ++i) {
      ss << ctx.buildArg(arg.inputTensorList(i)) << std::endl;
      if (i != arg.nInputTensors() - 1) {
         ss << ", ";
      }
   }
   ss << ")";

   ctx.addResult(&arg, ss.str());
}

std::string codegenIntegralImpl(RooPoisson &arg, int code, const char *rangeName, CodegenContext &ctx)
{
   assert(code == 1 || code == 2);
   std::string xName = ctx.getResult(arg.getX());
   if (!arg.getNoRounding())
      xName = "std::floor(" + xName + ")";

   auto &integrand = dynamic_cast<RooAbsRealLValue const &>(code == 1 ? arg.getX() : arg.getMean());
   // Since the integral function is the same for both codes, we need to make sure the indexed observables do not appear
   // in the function if they are not required.
   xName = code == 1 ? "0" : xName;
   return ctx.buildCall(mathFunc("poissonIntegral"), code, arg.getMean(), xName, integrand.getMin(rangeName),
                        integrand.getMax(rangeName), arg.getProtectNegativeMean());
}

std::string codegenIntegralImpl(RooPolyVar &arg, int, const char *rangeName, CodegenContext &ctx)
{
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.x());
   const double xmin = x.getMin(rangeName);
   const double xmax = x.getMax(rangeName);
   const unsigned sz = arg.coefList().size();
   if (!sz)
      return std::to_string(arg.lowestOrder() ? xmax - xmin : 0.0);

   return ctx.buildCall(mathFunc("polynomialIntegral"), arg.coefList(), sz, arg.lowestOrder(), xmin, xmax);
}

std::string codegenIntegralImpl(RooPolynomial &arg, int, const char *rangeName, CodegenContext &ctx)
{
   auto &x = dynamic_cast<RooAbsRealLValue const &>(arg.x());
   const double xmin = x.getMin(rangeName);
   const double xmax = x.getMax(rangeName);
   const unsigned sz = arg.coefList().size();
   if (!sz)
      return std::to_string(arg.lowestOrder() ? xmax - xmin : 0.0);

   return ctx.buildCall(mathFunc("polynomialIntegral<true>"), arg.coefList(), sz, arg.lowestOrder(), xmin, xmax);
}

std::string codegenIntegralImpl(RooRealSumPdf &arg, int code, const char *rangeName, CodegenContext &ctx)
{
   // Re-use translate, since integration is linear.
   return realSumPdfTranslateImpl(ctx, arg.funcIntListFromCache(code, rangeName), arg.coefList(), false);
}

std::string codegenIntegralImpl(RooUniform &arg, int code, const char *rangeName, CodegenContext &)
{
   // The integral of a uniform distribution is static, so we can just hardcode
   // the result in a string.
   return doubleToString(arg.analyticalIntegral(code, rangeName));
}

} // namespace RooFit::Experimental
