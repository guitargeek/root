/// \cond ROOFIT_INTERNAL

/*
 * Project: RooFit
 * Authors:
 *   Jonas Rembser, CERN 2023
 *
 * Copyright (c) 2023, CERN
 *
 * Redistribution and use in source and binary forms,
 * with or without modification, are permitted according to the terms
 * listed in LICENSE (http://roofit.sourceforge.net/license.txt)
 */

#ifndef RooFit_RooEvaluatorWrapper_h
#define RooFit_RooEvaluatorWrapper_h

#include <RooAbsData.h>
#include <RooFit/Evaluator.h>
#include <RooGlobalFunc.h>
#include <RooRealProxy.h>
#include <RooSetProxy.h>

#include <map>
#include <memory>
#include <stack>
#include <unordered_set>
#include <vector>

class ChangeOperModeRAII;
class RooAbsArg;
class RooAbsCategory;
class RooAbsPdf;

namespace RooFit::Experimental {

class RooFuncWrapper;

class RooEvaluatorWrapper final : public RooAbsReal {
public:
   RooEvaluatorWrapper(RooAbsReal &topNode, RooAbsData *data, bool useGPU, std::string const &rangeName,
                       RooAbsPdf const *simPdf, bool takeGlobalObservablesFromData, int nWorkers = 1);

   RooEvaluatorWrapper(const RooEvaluatorWrapper &other, const char *name = nullptr);

   ~RooEvaluatorWrapper() override;

   TObject *clone(const char *newname) const override { return new RooEvaluatorWrapper(*this, newname); }

   double defaultErrorLevel() const override { return _topNode->defaultErrorLevel(); }

   bool getParameters(const RooArgSet *observables, RooArgSet &outputSet, bool stripDisconnected = true) const override;

   bool setData(RooAbsData &data, bool cloneData) override;

   double getValV(const RooArgSet *) const override { return evaluate(); }

   void applyWeightSquared(bool flag) override { _topNode->applyWeightSquared(flag); }

   bool hasGradient() const override;
   bool hasHessian() const override;

   void gradient(double *out) const override;
   void hessian(double *out) const override;

   void generateGradient();
   void generateHessian();

   void setUseGeneratedFunctionCode(bool);
   void setParameterCountPenalty(double perParameter);
   void writeDebugMacro(std::string const &) const;

   std::unique_ptr<ChangeOperModeRAII> setOperModes(RooAbsArg::OperMode opMode);

   RooFit::Evaluator &evaluator() const;

   /// The RooFit object that this wrapper evaluates.
   RooAbsReal const &topNode() const { return *_topNode; }

protected:
   double evaluate() const override;

   bool redirectServersHook(const RooAbsCollection &newServerList, bool mustReplaceAll, bool nameChange,
                            bool isRecursiveStep) override;

private:
   void createFuncWrapper();
   double parameterCountPenalty() const;
   int countPenaltyParameters() const;

   mutable std::shared_ptr<RooFit::Evaluator> _evaluator; // created on first use, see evaluator()
   std::shared_ptr<RooFuncWrapper> _funcWrapper;
   RooRealProxy _topNode;
   RooAbsData *_data = nullptr;
   RooSetProxy _paramSet;
   std::string _rangeName;
   RooAbsPdf const *_pdf = nullptr;
   const bool _takeGlobalObservablesFromData;
   const bool _useGPU;
   const int _nWorkers;
   bool _useGeneratedFunctionCode = false;
   std::shared_ptr<std::stack<std::vector<double>>> _vectorBuffers; // storage of the data spans, shared with copies
   std::map<RooFit::Detail::DataKey, std::span<const double>> _dataSpans;
   double _penaltyPerParameter = 0.0;
   std::unordered_set<RooAbsArg const *> _penaltyParams; // floating parameters at creation
   int _nPenaltyParamsRef = 0;
   std::vector<RooAbsCategory const *> _penaltyCategories;
   mutable std::vector<int> _penaltyCategoryIndices;
   mutable std::map<std::vector<int>, int> _nPenaltyParamsCache; // by category indices
   mutable double _penalty = 0.0;
};

} // namespace RooFit::Experimental

#endif

/// \endcond
