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

/**
\internal
\file RooEvaluatorWrapper.cxx
\class RooEvaluatorWrapper
\ingroup Roofitcore

Wraps a RooFit::Evaluator that evaluates a RooAbsReal back into a RooAbsReal.
**/

#include "RooEvaluatorWrapper.h"

#include <RooAbsData.h>
#include <RooAbsPdf.h>
#include <RooMsgService.h>
#include <RooFit/Detail/RooChannelIndicatorPdf.h>
#include <RooRealSumPdf.h>
#include <RooRealVar.h>

#include "RooFit/BatchModeDataHelpers.h"
#include "RooFitImplHelpers.h"

#include <ROOT/StringUtils.hxx>
#include <TInterpreter.h>

#include <algorithm>
#include <cctype>
#include <deque>
#include <fstream>
#include <functional>
#include <limits>
#include <set>
#include <string_view>

namespace {

using IndexCategoryStates = std::map<std::string, std::map<std::string, int>>;

// Throws an exception if any value in `span` is outside of the (default,
// unnamed) range of `var`.
void checkObservableSpanInRange(RooRealVar const &var, std::string const &obsName, std::string const &datasetName,
                                std::span<const double> span)
{
   for (double val : span) {
      if (!var.inRange(val, nullptr)) {
         const double lo = var.getMin();
         const double hi = var.getMax();
         std::stringstream errMsg;
         errMsg << "RooAbsPdf::fitTo/createNLL: cannot evaluate the likelihood because dataset \"" << datasetName
                << "\" has an entry for observable \"" << obsName << "\" with value " << val
                << ", which is outside of its range [" << lo << ", " << hi << "]. The probability density is "
                << "normalized over exactly that range, so events outside of it would silently bias the fit. If "
                << "you want to fit only a subset of the data, define a named range and use it in the fit, for example:\n"
                << "    " << obsName << ".setRange(\"fitRange\", " << lo << ", " << hi << ");\n"
                << "    pdf.fitTo(data, RooFit::Range(\"fitRange\"));\n"
                << "This way, only the events inside \"fitRange\" enter the likelihood, consistent with how the "
                << "pdf is normalized.";
         oocoutE(nullptr, InputArguments) << errMsg.str() << std::endl;
         throw std::runtime_error(errMsg.str());
      }
   }
}

// Validates that no dataset entry lies outside of the range of the
// corresponding observable, for every real-valued observable of `pdf`. This
// check is skipped when a range name was explicitly given to the fit,
// because in that case out-of-range events are intentionally and
// consistently dropped by RooFit::BatchModeDataHelpers::getDataSpans().
void validateObservableRanges(RooAbsPdf const *pdf, RooAbsData const &data,
                              std::map<RooFit::Detail::DataKey, std::span<const double>> const &dataSpans)
{
   if (!pdf)
      return;

   RooArgSet obs;
   pdf->getObservables(data.get(), obs);
   for (RooAbsArg *arg : obs) {
      auto *realVar = dynamic_cast<RooRealVar *>(arg);
      if (!realVar)
         continue;
      auto it = dataSpans.find(RooFit::Detail::DataKey(realVar));
      if (it == dataSpans.end())
         continue;
      checkObservableSpanInRange(*realVar, realVar->GetName(), data.GetName(), it->second);
   }
}

// Throws an exception if the data for a pdf that is evaluated with the binned
// likelihood optimization doesn't consist of exactly one entry per bin of the
// pdf, ordered like the bins of a RooDataHist (last observable varying
// fastest). The optimization takes each entry as a bin, so any other layout
// gives a wrong likelihood. Only bins that are not fully in the fit range can
// be missing, and empty data is accepted, e.g. for a channel that is not in
// the dataset. The `observables` are the ones of the pdf, and the `dataSpans`
// have their values for the entries that the pdf is evaluated for, which are
// the ones of the channel with the name `channelName` if that is not empty.
// `givesYields` tells if the pdf values are bin yields and not densities.
// `hasEntries` tells if there are entries before the range selection.
void checkBinnedLikelihoodData(RooAbsReal const &pdf, RooArgSet const &observables, RooAbsData const &data,
                               std::string const &channelName, std::string const &rangeName,
                               std::map<RooFit::Detail::DataKey, std::span<const double>> const &dataSpans,
                               bool givesYields, std::function<bool()> const &hasEntries)
{
   auto fail = [&](std::string const &reason) {
      std::stringstream errMsg;
      errMsg << "RooAbsPdf::fitTo/createNLL: the dataset \"" << data.GetName() << "\" ";
      if (!channelName.empty()) {
         errMsg << "in channel \"" << channelName << "\" ";
      }
      errMsg << "can't be used with the binned likelihood optimization: " << reason
             << ". The optimization requires exactly one entry in each bin of the pdf, in the order of the bins, "
                "like in a RooDataHist with the binning of the pdf. To create the likelihood with this dataset, "
                "disable the binned likelihood optimization by calling "
                "setAttribute(\"BinnedLikelihood\", false) on the pdf that has this attribute. If you think that the "
                "optimization should work with this dataset, please report it by opening an issue on the ROOT GitHub "
                "repository.";
      oocoutE(nullptr, InputArguments) << errMsg.str() << std::endl;
      throw std::invalid_argument(errMsg.str());
   };

   const std::vector<std::string> subRanges = ROOT::Split(rangeName, ",", /*skipEmpty=*/true);

   // A bin that is partially in the range is `Maybe` in the range, because
   // the range selection of its entry depends on where it is in the bin.
   enum RangeState : char {
      Out,
      Maybe,
      In
   };

   struct Dim {
      std::string name;
      std::span<const double> values;
      std::vector<double> boundaries;
      std::vector<std::vector<RangeState>> inSubRange; // for each sub-range and bin
      std::size_t stride = 1;                          // in the index of all bins
      double tol = 0.;                                 // a few times the precision of the boundaries

      std::size_t nBins() const { return boundaries.size() - 1; }
      std::size_t bin(std::size_t iBin) const { return (iBin / stride) % nBins(); }
      double binWidth(std::size_t i) const { return boundaries[i + 1] - boundaries[i]; }
   };
   std::vector<Dim> dims;

   std::size_t nBins = 1;
   for (auto *dataVar : dynamic_range_cast<RooAbsRealLValue *>(*data.get())) {
      auto *obs = dataVar ? dynamic_cast<RooRealVar *>(observables.find(dataVar->GetName())) : nullptr;
      if (!obs)
         continue;
      auto found = dataSpans.find(RooFit::Detail::DataKey(obs));
      std::unique_ptr<std::list<double>> boundaries{pdf.binBoundaries(*obs, obs->getMin(), obs->getMax())};
      if (!boundaries || boundaries->size() < 2) {
         fail(std::string("the pdf provides no bin boundaries for the observable \"") + dataVar->GetName() + "\"");
      }
      dims.push_back({dataVar->GetName(),
                      found != dataSpans.end() ? found->second : std::span<const double>{},
                      {boundaries->begin(), boundaries->end()},
                      {}});
      Dim &dim = dims.back();
      dim.tol = 8 * std::numeric_limits<double>::epsilon() *
                std::max(std::abs(dim.boundaries.front()), std::abs(dim.boundaries.back()));
      // The range selection is done with the ranges of the data variables
      for (std::string const &subRange : subRanges) {
         dim.inSubRange.emplace_back();
         const double rangeLo = dataVar->getMin(subRange.c_str());
         const double rangeHi = dataVar->getMax(subRange.c_str());
         for (std::size_t i = 0; i < dim.nBins(); ++i) {
            const double lo = dim.boundaries[i];
            const double hi = dim.boundaries[i + 1];
            const bool isOut = rangeHi < lo - dim.tol || rangeLo > hi + dim.tol;
            dim.inSubRange.back().push_back(rangeLo <= lo && hi <= rangeHi ? In : (isOut ? Out : Maybe));
         }
      }
      nBins *= dim.nBins();
   }
   if (dims.empty())
      return;

   // The last observable varies fastest
   for (std::size_t i = dims.size() - 1; i > 0; --i) {
      dims[i - 1].stride = dims[i].stride * dims[i].nBins();
   }

   const std::size_t nEntries = dims.front().values.size();

   // The range selection is not applied to data with a single entry
   const bool isRanged = !subRanges.empty() && !(nBins == 1 && nEntries == 1);

   // No entries is only a mismatch if the range selection removed all of them
   if (nEntries == 0 && (!isRanged || !hasEntries()))
      return;

   // Like the range selection of the data, a bin is in the range if it is in
   // a sub-range in all observables
   std::vector<RangeState> binStates(nBins, isRanged ? Out : In);
   std::size_t nBinsInRange = 0;
   std::size_t nBinsMaybeInRange = 0;
   std::size_t endOfBinsInRange = 0;
   for (std::size_t iBin = 0; iBin < nBins; ++iBin) {
      RangeState &state = binStates[iBin];
      for (std::size_t iSub = 0; isRanged && iSub < subRanges.size(); ++iSub) {
         RangeState inSub = In;
         for (Dim const &dim : dims) {
            inSub = std::min(inSub, dim.inSubRange[iSub][dim.bin(iBin)]);
         }
         state = std::max(state, inSub);
      }
      nBinsMaybeInRange += state == Maybe;
      if (state == In) {
         ++nBinsInRange;
         endOfBinsInRange = iBin + 1;
      }
   }
   auto failNumEntries = [&]() {
      const std::string inRange = isRanged ? " in the fit range" : "";
      fail("it has " + std::to_string(nEntries) + " entries" + inRange + ", which doesn't match the " +
           std::to_string(nBinsInRange) + " bins of the pdf" + inRange);
   };
   if (nEntries < nBinsInRange || nEntries > nBinsInRange + nBinsMaybeInRange) {
      failNumEntries();
   }

   // The upper boundary belongs to the next bin, except for the last bin. A
   // value just below the lower boundary is accepted, because the bin that
   // the pdf finds for it depends on the rounding.
   auto isInBin = [&](std::size_t iEntry, std::size_t iBin) {
      return std::all_of(dims.begin(), dims.end(), [&](Dim const &dim) {
         const double val = dim.values[iEntry];
         const std::size_t i = dim.bin(iBin);
         return val >= dim.boundaries[i] - dim.tol &&
                (val < dim.boundaries[i + 1] || (i + 1 == dim.nBins() && val <= dim.boundaries[i + 1] + dim.tol));
      });
   };
   // If the entry might as well be in a next bin
   auto isAtUpperEdge = [&](std::size_t iEntry, std::size_t iBin) {
      return std::any_of(dims.begin(), dims.end(), [&](Dim const &dim) {
         return dim.values[iEntry] >= dim.boundaries[dim.bin(iBin) + 1] - dim.tol;
      });
   };

   // Without RooBinWidthFunctions in the pdf, the likelihood multiplies the
   // pdf values with the width of the bin at the position of the entry
   const bool usesBinWidths = !givesYields && dims.size() == 1;

   // The bins that the next entry can be in start at one of these positions.
   // There is more than one if an entry at a bin boundary could be in a bin
   // that might have been removed by the range selection, or in the next one.
   std::vector<std::size_t> positions{0};
   std::vector<std::size_t> nextPositions;

   for (std::size_t iEntry = 0; iEntry < nEntries; ++iEntry) {
      Dim const &dim0 = dims.front();
      bool binWidthMismatch = false;
      nextPositions.clear();
      for (std::size_t iBin : positions) {
         // An entry at a boundary is in one of the next bins up to this one
         std::size_t iBinEnd = nBins;
         for (; iBin < iBinEnd; ++iBin) {
            const RangeState state = binStates[iBin];
            if (state != Out && isInBin(iEntry, iBin)) {
               if (usesBinWidths &&
                   std::abs(dim0.binWidth(iBin) - dim0.binWidth(iEntry)) > 1e-6 * dim0.binWidth(iEntry)) {
                  binWidthMismatch = true;
               } else if (std::find(nextPositions.begin(), nextPositions.end(), iBin + 1) == nextPositions.end()) {
                  nextPositions.push_back(iBin + 1);
               }
               if (state == In || !isAtUpperEdge(iEntry, iBin))
                  break;
               iBinEnd = std::min(iBinEnd, iBin + dim0.stride + 1);
            } else if (state == In) {
               // Bins in the range can't be skipped
               break;
            }
         }
      }
      if (nextPositions.empty()) {
         if (binWidthMismatch) {
            fail("the fit range excludes bins, which is not supported for a pdf with bins of different widths that "
                 "is not built with RooBinWidthFunctions");
         }
         std::stringstream reason;
         reason << "entry " << iEntry << " (";
         for (Dim const &dim : dims) {
            reason << (&dim == &dims.front() ? "" : ", ") << dim.name << " = " << dim.values[iEntry];
         }
         reason << ") is not in the bin that is expected at its position";
         fail(reason.str());
      }
      positions.swap(nextPositions);
   }
   // All remaining bins must have been removed by the range selection
   if (std::none_of(positions.begin(), positions.end(), [&](std::size_t iBin) { return iBin >= endOfBinsInRange; })) {
      failNumEntries();
   }
}

// Runs checkBinnedLikelihoodData() for the pdf, or for the channels of a
// simultaneous pdf that was compiled into a mixture, where the binned
// likelihood optimization is active. In the mixture, the entries of a channel
// are the ones that its indicator selects from the concatenated dataset, and
// they have to be the bins of the channel in order, wherever they are in the
// dataset (see RooSimultaneous::compileForNormSet()).
void validateBinnedLikelihoodData(RooAbsPdf const *pdf, RooAbsData const &data, std::string const &rangeName,
                                  std::map<RooFit::Detail::DataKey, std::span<const double>> const &dataSpans)
{
   if (!pdf)
      return;

   bool isMixture = false;
   auto const *sumPdf = dynamic_cast<RooRealSumPdf const *>(pdf);
   const RooArgList noTerms;
   for (RooAbsArg *term : sumPdf ? sumPdf->funcList() : noTerms) {
      const char *channelName = term->getStringAttribute("MixtureBinnedChannel");
      if (!channelName)
         continue;
      isMixture = true;

      // The term is the product of the channel indicator and the channel pdf
      RooFit::Detail::RooChannelIndicatorPdf const *indicator = nullptr;
      RooAbsReal const *channelPdf = nullptr;
      for (RooAbsArg *server : term->servers()) {
         if (!server->isValueServer(*term))
            continue;
         if (server->getAttribute("BinaryMask")) {
            indicator = dynamic_cast<RooFit::Detail::RooChannelIndicatorPdf const *>(server);
         } else {
            channelPdf = dynamic_cast<RooAbsReal const *>(server);
         }
      }
      if (!indicator || !channelPdf) {
         throw std::logic_error(std::string("RooEvaluatorWrapper: the mixture term \"") + term->GetName() +
                                "\" is not the product of a channel indicator and a channel pdf");
      }

      // The entries of the channel, selected like in RooChannelIndicatorPdf
      std::vector<std::span<const double>> indexSpans;
      std::size_t nEntries = 0;
      for (RooAbsArg *indexVar : indicator->indexVars()) {
         auto found = dataSpans.find(RooFit::Detail::DataKey(indexVar));
         if (found == dataSpans.end()) {
            throw std::logic_error(std::string("RooEvaluatorWrapper: the index \"") + indexVar->GetName() +
                                   "\" of the simultaneous pdf is not in the data");
         }
         indexSpans.push_back(found->second);
         nEntries = std::max(nEntries, found->second.size());
      }
      std::vector<std::size_t> entries;
      for (std::size_t i = 0; i < nEntries; ++i) {
         bool isInChannel = true;
         for (std::size_t iVar = 0; iVar < indexSpans.size(); ++iVar) {
            auto const &span = indexSpans[iVar];
            isInChannel &= std::abs(span[span.size() == 1 ? 0 : i] - indicator->states()[iVar]) < 0.5;
         }
         if (isInChannel) {
            entries.push_back(i);
         }
      }

      RooArgSet obs;
      channelPdf->getObservables(data.get(), obs);
      std::deque<std::vector<double>> buffers;
      std::map<RooFit::Detail::DataKey, std::span<const double>> channelSpans;
      for (RooAbsArg *arg : obs) {
         auto found = dataSpans.find(RooFit::Detail::DataKey(arg));
         if (found == dataSpans.end())
            continue;
         auto const &span = found->second;
         std::vector<double> &buffer = buffers.emplace_back();
         buffer.reserve(entries.size());
         for (std::size_t i : entries) {
            buffer.push_back(span[span.size() == 1 ? 0 : i]);
         }
         channelSpans[found->first] = buffer;
      }

      // No range selection: the mixture compilation doesn't support ranged
      // fits with channels that use the binned likelihood optimization.
      checkBinnedLikelihoodData(*channelPdf, obs, data, channelName, "", channelSpans,
                                term->getAttribute("MixtureBinnedChannelYields"), [&]() { return !entries.empty(); });
   }

   if (!isMixture && pdf->getAttribute("BinnedLikelihoodActive")) {
      RooArgSet obs;
      pdf->getObservables(data.get(), obs);
      checkBinnedLikelihoodData(*pdf, obs, data, "", rangeName, dataSpans,
                                pdf->getAttribute("BinnedLikelihoodActiveYields"),
                                [&]() { return data.numEntries() > 0; });
   }
}

// The states of the index categories of the simultaneous mixtures in the
// graph, by label for each index variable (see
// RooChannelIndicatorPdf::indexCategoryStates()).
IndexCategoryStates mixtureIndexCategoryStates(RooAbsArg const &topNode)
{
   IndexCategoryStates out;
   RooArgSet nodes;
   topNode.treeNodeServerList(&nodes);
   for (RooAbsArg *node : nodes) {
      auto *indicator = dynamic_cast<RooFit::Detail::RooChannelIndicatorPdf const *>(node);
      if (!indicator)
         continue;
      auto const &states = indicator->indexCategoryStates();
      for (std::size_t i = 0; i < states.size(); ++i) {
         out[indicator->indexVars()[i].GetName()] = states[i];
      }
   }
   return out;
}

// Like RooAbsData::split(), the channels of a simultaneous mixture are matched
// to the data by the labels of the index states. The data categories can use
// other indices for the same labels, so their columns are recoded. Only
// filled for the categories whose indices differ.
struct IndexRecoding {
   std::map<std::string, std::map<int, int>> dataToPdf;
   std::map<std::string, std::map<int, int>> pdfToData;
};

IndexRecoding makeIndexRecoding(IndexCategoryStates const &pdfStates, RooAbsData const &data)
{
   IndexRecoding out;
   for (auto const &[name, pdfIndices] : pdfStates) {
      auto *dataCat = dynamic_cast<RooAbsCategory const *>(data.get()->find(name.c_str()));
      if (!dataCat)
         continue;
      std::set<int> pdfIndexSet;
      for (auto const &item : pdfIndices) {
         pdfIndexSet.insert(item.second);
      }
      // Labels that the pdf doesn't know select no channel
      const int noPdfIndex = pdfIndexSet.empty() ? 0 : *pdfIndexSet.rbegin() + 1;
      std::map<int, int> dataToPdf;
      bool differ = false;
      for (auto const &[label, dataIndex] : *dataCat) {
         auto found = pdfIndices.find(label);
         int pdfIndex = dataIndex;
         if (found != pdfIndices.end()) {
            pdfIndex = found->second;
         } else if (pdfIndexSet.count(dataIndex)) {
            pdfIndex = noPdfIndex;
         }
         differ |= pdfIndex != dataIndex;
         dataToPdf[dataIndex] = pdfIndex;
      }
      if (!differ)
         continue;
      int noDataIndex = 0;
      for (auto const &item : *dataCat) {
         noDataIndex = std::max(noDataIndex, item.second + 1);
      }
      std::map<int, int> &pdfToData = out.pdfToData[name];
      for (auto const &[label, pdfIndex] : pdfIndices) {
         pdfToData[pdfIndex] = dataCat->hasLabel(label) ? dataCat->lookupIndex(label) : noDataIndex;
      }
      out.dataToPdf[name] = std::move(dataToPdf);
   }
   return out;
}

void recodeIndexSpans(std::map<RooFit::Detail::DataKey, std::span<const double>> &spans, IndexRecoding const &recoding,
                      std::stack<std::vector<double>> &buffers)
{
   for (auto &[key, span] : spans) {
      auto found = recoding.dataToPdf.find(key->GetName());
      if (found == recoding.dataToPdf.end())
         continue;
      std::vector<double> &buffer = buffers.emplace(span.size());
      for (std::size_t i = 0; i < span.size(); ++i) {
         auto item = found->second.find(static_cast<int>(span[i]));
         buffer[i] = item != found->second.end() ? item->second : span[i];
      }
      span = buffer;
   }
}

// Translates the "<index> == <state index>" comparisons that
// RooSimultaneous::compileForNormSet() writes into the data selection cut of
// a mixture to the indices of the data categories.
std::string recodeCut(std::string const &cut, IndexRecoding const &recoding)
{
   if (recoding.pdfToData.empty())
      return cut;
   auto isNameChar = [](char c) { return std::isalnum(static_cast<unsigned char>(c)) || c == '_'; };
   constexpr std::string_view eq = " == ";
   std::string out;
   std::size_t i = 0;
   while (i < cut.size()) {
      if (!isNameChar(cut[i])) {
         out += cut[i++];
         continue;
      }
      std::size_t end = i;
      while (end < cut.size() && isNameChar(cut[end]))
         ++end;
      const std::string name = cut.substr(i, end - i);
      out += name;
      i = end;
      auto found = recoding.pdfToData.find(name);
      if (found == recoding.pdfToData.end() || cut.compare(i, eq.size(), eq) != 0)
         continue;
      const std::size_t numBegin = i + eq.size();
      std::size_t numEnd = numBegin + (numBegin < cut.size() && cut[numBegin] == '-');
      const std::size_t digitsBegin = numEnd;
      while (numEnd < cut.size() && std::isdigit(static_cast<unsigned char>(cut[numEnd])))
         ++numEnd;
      if (numEnd == digitsBegin)
         continue;
      const int pdfIndex = std::stoi(cut.substr(numBegin, numEnd - numBegin));
      auto item = found->second.find(pdfIndex);
      out += eq;
      out += std::to_string(item != found->second.end() ? item->second : pdfIndex);
      i = numEnd;
   }
   return out;
}

} // namespace

namespace RooFit::Experimental {

RooEvaluatorWrapper::RooEvaluatorWrapper(RooAbsReal &topNode, RooAbsData *data, bool useGPU,
                                         std::string const &rangeName, RooAbsPdf const *pdf,
                                         bool takeGlobalObservablesFromData, int nWorkers)
   : RooAbsReal{"RooEvaluatorWrapper", "RooEvaluatorWrapper"},
     _topNode("topNode", "top node", this, topNode, false, false),
     _data{data},
     _paramSet("paramSet", "Set of parameters", this),
     _rangeName{rangeName},
     _pdf{pdf},
     _takeGlobalObservablesFromData{takeGlobalObservablesFromData},
     _useGPU{useGPU},
     _nWorkers{nWorkers},
     _indexCatStates{mixtureIndexCategoryStates(topNode)}
{
   if (data) {
      setData(*data, false);
   }
   _paramSet.add(evaluator().getParameters());
   for (auto const &item : _dataSpans) {
      _paramSet.remove(*_paramSet.find(item.first->GetName()));
   }
}

RooEvaluatorWrapper::RooEvaluatorWrapper(const RooEvaluatorWrapper &other, const char *name)
   : RooAbsReal{other, name},
     _evaluator{other._evaluator},
     _topNode("topNode", this, other._topNode),
     _data{other._data},
     _paramSet("paramSet", "Set of parameters", this),
     _rangeName{other._rangeName},
     _pdf{other._pdf},
     _takeGlobalObservablesFromData{other._takeGlobalObservablesFromData},
     _useGPU{other._useGPU},
     _nWorkers{other._nWorkers},
     _vectorBuffers{other._vectorBuffers},
     _dataSpans{other._dataSpans},
     _indexCatStates{other._indexCatStates}
{
   _paramSet.add(other._paramSet);
}

RooEvaluatorWrapper::~RooEvaluatorWrapper() = default;

/// The evaluator for the computation graph of the top node. A copy shares it
/// with the original as long as it shares the top node.
RooFit::Evaluator &RooEvaluatorWrapper::evaluator() const
{
   if (!_evaluator) {
      _evaluator = std::make_shared<RooFit::Evaluator>(*_topNode, _useGPU);
      if (_nWorkers > 1 && !_useGPU) {
         _evaluator->setNThreads(_nWorkers);
      }
      for (auto const &item : _dataSpans) {
         _evaluator->setInput(item.first->GetName(), item.second, false);
      }
   }
   return *_evaluator;
}

/// The evaluator is bound to the nodes of the computation graph it was created
/// for. It is dropped if the top node got replaced, as in a deep clone, or if
/// the redirection continues into the computation graph. Otherwise, the
/// wrapper would keep following the old nodes, in particular the parameters of
/// the object it was cloned from.
bool RooEvaluatorWrapper::redirectServersHook(const RooAbsCollection &newServerList, bool mustReplaceAll,
                                              bool nameChange, bool isRecursiveStep)
{
   if (_evaluator && (isRecursiveStep || &_evaluator->topNode() != _topNode.absArg())) {
      _evaluator.reset();
   }
   return RooAbsReal::redirectServersHook(newServerList, mustReplaceAll, nameChange, isRecursiveStep);
}

bool RooEvaluatorWrapper::getParameters(const RooArgSet *observables, RooArgSet &outputSet,
                                        bool stripDisconnected) const
{
   outputSet.add(evaluator().getParameters());
   if (observables) {
      outputSet.remove(*observables, /*silent*/ false, /*matchByNameOnly*/ true);
   }
   // Exclude the data variables from the parameters which are not global observables
   for (auto const &item : _dataSpans) {
      if (_data->getGlobalObservables() && _data->getGlobalObservables()->find(item.first->GetName())) {
         continue;
      }
      RooAbsArg *found = outputSet.find(item.first->GetName());
      if (found) {
         outputSet.remove(*found);
      }
   }
   // If we take the global observables as data, we have to return these as
   // parameters instead of the parameters in the model. Otherwise, the
   // constant parameters in the fit result that are global observables will
   // not have the right values.
   if (_takeGlobalObservablesFromData && _data->getGlobalObservables()) {
      outputSet.replace(*_data->getGlobalObservables());
   }

   // The disconnected parameters are stripped away in
   // RooAbsArg::getParametersHook(), that is only called in the original
   // RooAbsArg::getParameters() implementation. So he have to call it to
   // identify disconnected parameters to remove.
   if (stripDisconnected) {
      RooArgSet paramsStripped;
      _topNode->getParameters(observables, paramsStripped, true);
      RooArgSet toRemove;
      for (RooAbsArg *param : outputSet) {
         if (!paramsStripped.find(param->GetName())) {
            toRemove.add(*param);
         }
      }
      outputSet.remove(toRemove, /*silent*/ false, /*matchByNameOnly*/ true);
   }

   return false;
}

/// @brief  A wrapper class to store a C++ function of type 'double (*)(double*, double*)'.
/// The parameters can be accessed as params[<relative position of param in paramSet>] in the function body.
/// The observables can be accessed as obs[i + j], where i represents the observable position and j
/// represents the data entry.
class RooFuncWrapper {
public:
   RooFuncWrapper(RooAbsReal &obj, const RooAbsData *data, RooArgSet const &paramSet, std::string const &rangeName,
                  bool skipZeroWeights, IndexRecoding const &indexRecoding);

   bool hasGradient() const { return _hasGradient; }
   bool hasHessian() const { return _hasHessian; }
   void gradient(double *out) const
   {
      updateGradientVarBuffer();
      std::fill(out, out + _params.size(), 0.0);
      _grad(_varBuffer.data(), _observables.data(), _xlArr.data(), out);
   }
   void hessian(double *out) const
   {
      updateGradientVarBuffer();
      std::fill(out, out + _params.size() * _params.size(), 0.0);
      _hessian(_varBuffer.data(), _observables.data(), _xlArr.data(), out);
   }

   void createGradient();
   void createHessian();

   void writeDebugMacro(std::string const &) const;

   std::vector<std::string> const &collectedFunctions() { return _collectedFunctions; }

   double evaluate() const
   {
      updateGradientVarBuffer();
      return _func(_varBuffer.data(), _observables.data(), _xlArr.data());
   }

   void loadData(RooAbsData const &data, std::string const &rangeName, bool skipZeroWeights,
                 IndexRecoding const &indexRecoding);

private:
   void updateGradientVarBuffer() const;

   void buildFuncAndGradFunctors();

   using Func = double (*)(double *, double const *, double const *);
   using Grad = void (*)(double *, double const *, double const *, double *);
   using Hessian = void (*)(double *, double const *, double const *, double *);

   RooArgList _params;
   std::string _funcName;
   Func _func;
   Grad _grad = nullptr;
   Hessian _hessian = nullptr;
   bool _hasGradient = false;
   bool _hasHessian = false;
   mutable std::vector<double> _varBuffer;
   std::vector<double> _observables;
   std::unordered_map<RooFit::Detail::DataKey, std::size_t> _obsInfos;
   std::vector<double> _xlArr;
   std::vector<std::string> _collectedFunctions;
};

namespace {

void replaceAll(std::string &str, const std::string &from, const std::string &to)
{
   if (from.empty())
      return;
   size_t start_pos = 0;
   while ((start_pos = str.find(from, start_pos)) != std::string::npos) {
      str.replace(start_pos, from.length(), to);
      start_pos += to.length(); // In case 'to' contains 'from', like replacing 'x' with 'yx'
   }
}

auto getDependsOnData(RooAbsReal &obj, RooArgSet const &dataObs)
{
   RooArgSet serverSet;
   RooHelpers::getSortedComputationGraph(obj, serverSet);

   std::unordered_set<RooFit::Detail::DataKey> dependsOnData;
   for (RooAbsArg *arg : dataObs) {
      dependsOnData.insert(arg);
   }

   for (RooAbsArg *arg : serverSet) {
      for (RooAbsArg *server : arg->servers()) {
         if (server->isValueServer(*arg)) {
            if (dependsOnData.find(server) != dependsOnData.end() && !arg->isReducerNode()) {
               dependsOnData.insert(arg);
               break;
            }
         }
      }
   }

   return dependsOnData;
}

} // namespace

RooFuncWrapper::RooFuncWrapper(RooAbsReal &obj, const RooAbsData *data, RooArgSet const &paramSet,
                               std::string const &rangeName, bool skipZeroWeights, IndexRecoding const &indexRecoding)
{
   // Load the observables from the dataset
   if (data) {
      loadData(*data, rangeName, skipZeroWeights, indexRecoding);
   }

   // Define the parameters
   for (auto *param : paramSet) {
      if (_obsInfos.find(param) == _obsInfos.end()) {
         _params.add(*param);
      }
   }
   _varBuffer.resize(_params.size());

   // Figure out which part of the computation graph depends on data
   std::unordered_set<RooFit::Detail::DataKey> dependsOnData;
   if (data) {
      dependsOnData = getDependsOnData(obj, *data->get());
   }

   // Set up the code generation context
   RooFit::Experimental::CodegenContext ctx;

   // First update the result variable of params in the compute graph to in[<position>].
   int idx = 0;
   for (RooAbsArg *param : _params) {
      ctx.addResult(param, "params[" + std::to_string(idx) + "]");
      idx++;
   }

   for (auto const &item : _obsInfos) {
      const char *obsName = item.first->GetName();
      ctx.addResult(obsName, "obs");
      ctx.addVecObs(obsName, item.second);
   }

   // Declare the function and create its derivative.
   auto print = [](std::string const &msg) { oocoutI(nullptr, Fitting) << msg << std::endl; };
   ROOT::Math::Util::TimingScope timingScope(print, "Function JIT time:");
   _funcName = ctx.buildFunction(obj, dependsOnData);

   // Make sure the codegen implementations are known to the interpreter
   gInterpreter->Declare("#include <RooFit/CodegenImpl.h>\n");

   if (!gInterpreter->Declare(ctx.collectedCode().c_str())) {
      std::stringstream errorMsg;
      std::string debugFileName = "_codegen_" + _funcName + ".cxx";
      errorMsg << "Function " << _funcName << " could not be compiled. See above for details. Full code dumped to file "
               << debugFileName << " for debugging";
      {
         std::ofstream outFile;
         outFile.open(debugFileName.c_str());
         outFile << ctx.collectedCode();
      }
      oocoutE(nullptr, InputArguments) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str().c_str());
   }

   _func = reinterpret_cast<Func>(gInterpreter->ProcessLine((_funcName + ";").c_str()));

   _xlArr = ctx.xlArr();
   _collectedFunctions = ctx.collectedFunctions();
}

void RooFuncWrapper::loadData(RooAbsData const &data, std::string const &rangeName, bool skipZeroWeights,
                              IndexRecoding const &indexRecoding)
{
   // Extract observables
   std::stack<std::vector<double>> vectorBuffers; // for data loading
   auto spans = RooFit::BatchModeDataHelpers::getDataSpans(data, rangeName, skipZeroWeights, false, vectorBuffers);
   recodeIndexSpans(spans, indexRecoding, vectorBuffers);

   _observables.clear();
   // The first elements contain the sizes of the packed observable arrays
   std::size_t total = 0;
   _observables.reserve(2 * spans.size());
   std::size_t idx = 0;
   for (auto const &item : spans) {
      _obsInfos.emplace(item.first, idx);
      _observables.push_back(total + 2 * spans.size());
      _observables.push_back(item.second.size());
      total += item.second.size();
      idx += 1;
   }
   idx = 0;
   for (auto const &item : spans) {
      std::size_t n = item.second.size();
      _observables.reserve(_observables.size() + n);
      for (std::size_t i = 0; i < n; ++i) {
         _observables.push_back(item.second[i]);
      }
      idx += n;
   }
}

void RooFuncWrapper::createGradient()
{
#ifdef ROOFIT_CLAD
   std::string gradName = _funcName + "_grad_0";
   std::string requestName = _funcName + "_req";

   // Calculate gradient
   gInterpreter->Declare("#include <Math/CladDerivator.h>\n");
   // disable clang-format for making the following code unreadable.
   // clang-format off
   std::stringstream requestFuncStrm;
   requestFuncStrm << "#pragma clad ON\n"
                      "void " << requestName << "() {\n"
                      "  clad::gradient(" << _funcName << ", \"params\");\n"
                      "}\n"
                      "#pragma clad OFF";
   // clang-format on
   auto print = [](std::string const &msg) { oocoutI(nullptr, Fitting) << msg << std::endl; };

   bool cladSuccess = false;
   {
      ROOT::Math::Util::TimingScope timingScope(print, "Gradient generation time:");
      cladSuccess = !gInterpreter->Declare(requestFuncStrm.str().c_str());
   }
   if (cladSuccess) {
      std::stringstream errorMsg;
      errorMsg << "Function could not be differentiated. See above for details.";
      oocoutE(nullptr, InputArguments) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str().c_str());
   }

   // Clad provides different overloads for the gradient, and we need to
   // resolve to the one that we want. Without the static_cast, getting the
   // function pointer would be ambiguous.
   std::stringstream ss;
   ROOT::Math::Util::TimingScope timingScope(print, "Gradient IR to machine code time:");
   ss << "static_cast<void (*)(double *, double const *, double const *, double *)>(" << gradName << ");";
   _grad = reinterpret_cast<Grad>(gInterpreter->ProcessLine(ss.str().c_str()));
   _hasGradient = true;
#else
   _hasGradient = false;
   std::stringstream errorMsg;
   errorMsg << "Function could not be differentiated since ROOT was built without Clad support.";
   oocoutE(nullptr, InputArguments) << errorMsg.str() << std::endl;
   throw std::runtime_error(errorMsg.str().c_str());
#endif
}

void RooFuncWrapper::createHessian()
{
#ifdef ROOFIT_CLAD
   std::string hessianName = _funcName + "_hessian_0";
   std::string requestName = _funcName + "_hessian_req";

   // Calculate Hessian
   gInterpreter->Declare("#include <Math/CladDerivator.h>\n");
   // disable clang-format for making the following code unreadable.
   // clang-format off
   std::stringstream requestFuncStrm;
   std::string paramsStr =
      _params.size() == 1 ? "\"params[0]\"" : ("\"params[0:" + std::to_string(_params.size() - 1) + "]\"");
   requestFuncStrm << "#pragma clad ON\n"
                      "void " << requestName << "() {\n"
                      "  clad::hessian(" << _funcName << ", " << paramsStr << ");\n"
                      "}\n"
                      "#pragma clad OFF";
   // clang-format on
   auto print = [](std::string const &msg) { oocoutI(nullptr, Fitting) << msg << std::endl; };

   bool cladSuccess = false;
   {
      ROOT::Math::Util::TimingScope timingScope(print, "Hessian generation time:");
      cladSuccess = !gInterpreter->Declare(requestFuncStrm.str().c_str());
   }
   if (cladSuccess) {
      std::stringstream errorMsg;
      errorMsg << "Function could not be differentiated. See above for details.";
      oocoutE(nullptr, InputArguments) << errorMsg.str() << std::endl;
      throw std::runtime_error(errorMsg.str().c_str());
   }

   // Clad provides different overloads for the Hessian, and we need to
   // resolve to the one that we want. Without the static_cast, getting the
   // function pointer would be ambiguous.
   std::stringstream ss;
   ROOT::Math::Util::TimingScope timingScope(print, "Hessian IR to machine code time:");
   ss << "static_cast<void (*)(double *, double const *, double const *, double *)>(" << hessianName << ");";
   _hessian = reinterpret_cast<Hessian>(gInterpreter->ProcessLine(ss.str().c_str()));
   _hasHessian = true;
#else
   _hasHessian = false;
   std::stringstream errorMsg;
   errorMsg << "Function could not be differentiated since ROOT was built without Clad support.";
   oocoutE(nullptr, InputArguments) << errorMsg.str() << std::endl;
   throw std::runtime_error(errorMsg.str().c_str());
#endif
}

void RooFuncWrapper::updateGradientVarBuffer() const
{
   std::transform(_params.begin(), _params.end(), _varBuffer.begin(), [](RooAbsArg *obj) {
      return obj->isCategory() ? static_cast<RooAbsCategory *>(obj)->getCurrentIndex()
                               : static_cast<RooAbsReal *>(obj)->getVal();
   });
}

/// @brief Dumps a macro "filename.C" that can be used to test and debug the generated code and gradient.
void RooFuncWrapper::writeDebugMacro(std::string const &filename) const
{
   std::stringstream allCode;
   std::set<std::string> seenFunctions;

   // Remove duplicated declared functions
   for (std::string const &name : _collectedFunctions) {
      if (seenFunctions.count(name) > 0) {
         continue;
      }
      seenFunctions.insert(name);
      std::unique_ptr<TInterpreterValue> v = gInterpreter->MakeInterpreterValue();
      gInterpreter->Evaluate(name.c_str(), *v);
      std::string s = v->ToString();
      for (int i = 0; i < 2; ++i) {
         s = s.erase(0, s.find('\n') + 1);
      }
      allCode << s << std::endl;
   }

   std::ofstream outFile;
   std::string paramsStr =
      _params.size() == 1 ? "\"params[0]\"" : ("\"params[0:" + std::to_string(_params.size() - 1) + "]\"");
   outFile.open(filename + ".C");
   outFile << R"(//auto-generated test macro
#include <RooFit/Detail/MathFuncs.h>
#include <Math/CladDerivator.h>

//#define DO_HESSIAN

)" << allCode.str()
           << R"(
#pragma clad ON
void gradient_request() {
  clad::gradient()"
           << _funcName << R"(, "params");
#ifdef DO_HESSIAN
   clad::hessian()"
           << _funcName << ", " << paramsStr << R"();
#endif
}
#pragma clad OFF
)";

   updateGradientVarBuffer();

   auto writeVector = [&](std::string const &name, std::span<const double> vec) {
      std::stringstream decl;
      decl << "std::vector<double> " << name << " = {";
      for (std::size_t i = 0; i < vec.size(); ++i) {
         if (i % 10 == 0)
            decl << "\n    ";
         decl << vec[i];
         if (i < vec.size() - 1)
            decl << ", ";
      }
      decl << "\n};\n";

      std::string declStr = decl.str();

      replaceAll(declStr, "inf", "std::numeric_limits<double>::infinity()");
      replaceAll(declStr, "nan", "NAN");

      outFile << declStr;
   };

   outFile << "// clang-format off\n" << std::endl;
   writeVector("parametersVec", _varBuffer);
   outFile << std::endl;
   writeVector("observablesVec", _observables);
   outFile << std::endl;
   writeVector("auxConstantsVec", _xlArr);
   outFile << std::endl;
   outFile << "// clang-format on\n" << std::endl;

   outFile << R"(
// To run as a ROOT macro
void )" << filename
           << R"(()
{
   const std::size_t n = parametersVec.size();

   std::vector<double> gradientVec(n);

   auto func = [&](std::span<double> params) {
      return )"
           << _funcName << R"((params.data(), observablesVec.data(), auxConstantsVec.data());
   };
   auto grad = [&](std::span<double> params, std::span<double> out) {
      return )"
           << _funcName << R"(_grad_0(parametersVec.data(), observablesVec.data(), auxConstantsVec.data(),
                                        out.data());
   };

   grad(parametersVec, gradientVec);

   auto numDiff = [&](int i) {
      const double eps = 1e-6;
      std::vector<double> p{parametersVec};
      p[i] = parametersVec[i] - eps;
      double funcValDown = func(p);
      p[i] = parametersVec[i] + eps;
      double funcValUp = func(p);
      return (funcValUp - funcValDown) / (2 * eps);
   };

   for (std::size_t i = 0; i < parametersVec.size(); ++i) {
      std::cout << i << ":" << std::endl;
      std::cout << "  numr : " << numDiff(i) << std::endl;
      std::cout << "  clad : " << gradientVec[i] << std::endl;
   }

#ifdef DO_HESSIAN
   std::cout << "\n";

   auto hess = [&](std::span<double> params, std::span<double> out) {
      return )"
           << _funcName << R"(_hessian_0(params.data(), observablesVec.data(), auxConstantsVec.data(), out.data());
   };

   std::vector<double> hessianVec(n * n);
   hess(parametersVec, hessianVec);

   // ---------- Numerical Hessian ----------
   // Uses central differences:
   // diag: (f(x+ei)-2f(x)+f(x-ei))/eps^2
   // offdiag: (f(++ ) - f(+-) - f(-+) + f(--)) / (4 eps^2)
   auto numHess = [&](std::size_t i, std::size_t j) {
      const double eps = 1e-5; // often needs to be a bit larger than grad eps
      std::vector<double> p(parametersVec.begin(), parametersVec.end());

      if (i == j) {
         const double f0 = func(p);

         p[i] = parametersVec[i] + eps;
         const double fUp = func(p);

         p[i] = parametersVec[i] - eps;
         const double fDown = func(p);

         return (fUp - 2.0 * f0 + fDown) / (eps * eps);
      } else {
         // f(x_i + eps, x_j + eps)
         p[i] = parametersVec[i] + eps;
         p[j] = parametersVec[j] + eps;
         const double fPP = func(p);

         // f(x_i + eps, x_j - eps)
         p[i] = parametersVec[i] + eps;
         p[j] = parametersVec[j] - eps;
         const double fPM = func(p);

         // f(x_i - eps, x_j + eps)
         p[i] = parametersVec[i] - eps;
         p[j] = parametersVec[j] + eps;
         const double fMP = func(p);

         // f(x_i - eps, x_j - eps)
         p[i] = parametersVec[i] - eps;
         p[j] = parametersVec[j] - eps;
         const double fMM = func(p);

         return (fPP - fPM - fMP + fMM) / (4.0 * eps * eps);
      }
   };

   // Compute full numerical Hessian
   std::vector<double> numHessianVec(n * n);
   for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
         numHessianVec[i + n * j] = numHess(i, j); // keep same layout as your print
      }
   }

   // ---------- Compare & print ----------
   std::cout << "Hessian comparison (clad vs numeric vs diff):\n\n";

   for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
         const std::size_t idx = i + n * j; // same indexing you used
         const double cladH = hessianVec[idx];
         const double numH = numHessianVec[idx];
         const double diff = cladH - numH;

         std::cout << "[" << i << "," << j << "] "
                   << "clad=" << cladH << "  num=" << numH << "  diff=" << diff << "\n";
      }
   }

   std::cout << "\nRaw Clad Hessian matrix:\n";
   for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
         std::cout << hessianVec[i + n * j] << "   ";
      }
      std::cout << "\n";
   }

   std::cout << "\nRaw Numerical Hessian matrix:\n";
   for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
         std::cout << numHessianVec[i + n * j] << "   ";
      }
      std::cout << "\n";
   }
#endif
}
)";
}

double RooEvaluatorWrapper::evaluate() const
{
   if (_useGeneratedFunctionCode)
      return _funcWrapper->evaluate();

   RooFit::Evaluator &eval = evaluator();

   eval.setOffsetMode(hideOffset() ? RooFit::EvalContext::OffsetMode::WithoutOffset
                                   : RooFit::EvalContext::OffsetMode::WithOffset);

   return eval.run()[0];
}

bool RooEvaluatorWrapper::setData(RooAbsData &data, bool /*cloneData*/)
{
   // To make things easier for RooFit, we only support resetting with
   // datasets that have the same structure, e.g. the same columns and global
   // observables. This is anyway the usecase: resetting same-structured data
   // when iterating over toys.
   constexpr auto errMsg = "Error in RooAbsReal::setData(): only resetting with same-structured data is supported.";

   _data = &data;
   bool isInitializing = _paramSet.empty();
   const IndexRecoding indexRecoding = makeIndexRecoding(_indexCatStates, data);

   // If the compiled pdf declares that it only describes a subset of the
   // data rows, evaluate on a reduced copy of the dataset. This is how a
   // simultaneous pdf compiled into a mixture reproduces e.g. the
   // channel-splitting behavior of dropping the entries of index states that
   // have no pdf attached.
   _selectedData.reset();
   if (_pdf) {
      if (const char *cut = _pdf->getStringAttribute("DataSelectionCut")) {
         // Known limitation: reduce() also drops entries where any column
         // lies outside its variable's current range, a validity filter that
         // the plain span-based data loading does not apply.
         _selectedData = std::unique_ptr<RooAbsData>{data.reduce(RooFit::Cut(recodeCut(cut, indexRecoding).c_str()))};
         if (data.getGlobalObservables()) {
            _selectedData->setGlobalObservables(*data.getGlobalObservables());
         }
      }
   }

   // Copies of this wrapper might still use the old buffers
   _vectorBuffers = std::make_shared<std::stack<std::vector<double>>>();
   const bool isChi2 = _topNode->getAttribute("Chi2EvaluationActive");
   bool skipZeroWeights =
      !isChi2 &&
      (!_pdf || !(_pdf->getAttribute("BinnedLikelihoodActive") || _pdf->getAttribute("MixedBinnedLikelihoodActive")));
   // When the compiled pdf declares a data selection cut, that cut encodes
   // the complete row selection, including any fit-range selection, so the
   // generic range-based selection of the data loading must not be applied
   // on top of it.
   const std::string rangeNameForLoading = _selectedData ? "" : _rangeName;

   _dataSpans = RooFit::BatchModeDataHelpers::getDataSpans(*dataForEval(), rangeNameForLoading, skipZeroWeights,
                                                           _takeGlobalObservablesFromData, *_vectorBuffers);
   recodeIndexSpans(_dataSpans, indexRecoding, *_vectorBuffers);
   if (_rangeName.empty()) {
      validateObservableRanges(_pdf, *dataForEval(), _dataSpans);
   }
   validateBinnedLikelihoodData(_pdf, *_data, _rangeName, _dataSpans);
   // For the structure comparison, only the columns that the computation
   // graph actually consumes matter: datasets can carry auxiliary columns
   // (like the weight variable of a weighted dataset, whose values reach the
   // graph via the dedicated weight spans) that are irrelevant for the
   // evaluation and can legitimately differ between e.g. an observed dataset
   // and generated toys.
   // The evaluator is created here if needed, because only it knows which
   // columns it consumes.
   RooFit::Evaluator &eval = evaluator();
   std::size_t nUsedSpans = 0;
   for (auto const &item : _dataSpans) {
      const char *name = item.first->GetName();
      if (!eval.setInput(name, item.second, false)) {
         continue;
      }
      ++nUsedSpans;
      if (_paramSet.find(name)) {
         coutE(DataHandling) << errMsg << std::endl;
         throw std::runtime_error(errMsg);
      }
   }
   if (!isInitializing && nUsedSpans != _nUsedDataSpans) {
      coutE(DataHandling) << errMsg << std::endl;
      throw std::runtime_error(errMsg);
   }
   _nUsedDataSpans = nUsedSpans;
   if (_funcWrapper) {
      _funcWrapper->loadData(*dataForEval(), rangeNameForLoading, skipZeroWeights, indexRecoding);
   }
   return true;
}

void RooEvaluatorWrapper::createFuncWrapper()
{
   // Get the parameters.
   RooArgSet paramSet;
   this->getParameters(_data ? _data->get() : nullptr, paramSet, /*stripDisconnected=*/false);

   const bool isChi2 = _topNode->getAttribute("Chi2EvaluationActive");
   const bool skipZeroWeights = !isChi2 && (!_pdf || !_pdf->getAttribute("BinnedLikelihoodActive"));
   const IndexRecoding indexRecoding = _data ? makeIndexRecoding(_indexCatStates, *_data) : IndexRecoding{};
   _funcWrapper = std::make_unique<RooFuncWrapper>(
      *_topNode, dataForEval(), paramSet, _selectedData ? std::string{} : _rangeName, skipZeroWeights, indexRecoding);
}

void RooEvaluatorWrapper::generateGradient()
{
   if (!_funcWrapper)
      createFuncWrapper();
   if (!_funcWrapper->hasGradient())
      _funcWrapper->createGradient();
}

void RooEvaluatorWrapper::generateHessian()
{
   if (!_funcWrapper)
      createFuncWrapper();
   if (!_funcWrapper->hasHessian())
      _funcWrapper->createHessian();
}

void RooEvaluatorWrapper::setUseGeneratedFunctionCode(bool flag)
{
   _useGeneratedFunctionCode = flag;
   if (!_funcWrapper && _useGeneratedFunctionCode)
      createFuncWrapper();
}

void RooEvaluatorWrapper::gradient(double *out) const
{
   _funcWrapper->gradient(out);
}

void RooEvaluatorWrapper::hessian(double *out) const
{
   _funcWrapper->hessian(out);
}

bool RooEvaluatorWrapper::hasGradient() const
{
   return _funcWrapper && _funcWrapper->hasGradient();
}

bool RooEvaluatorWrapper::hasHessian() const
{
   return _funcWrapper && _funcWrapper->hasHessian();
}

void RooEvaluatorWrapper::writeDebugMacro(std::string const &filename) const
{
   if (_funcWrapper)
      return _funcWrapper->writeDebugMacro(filename);
}

std::unique_ptr<ChangeOperModeRAII> RooEvaluatorWrapper::setOperModes(RooAbsArg::OperMode opMode)
{
   return evaluator().setOperModes(opMode);
}

} // namespace RooFit::Experimental

/// \endcond
