/**
@file  pyfunctions5.hpp
@brief Implementation of Python callable functions for delta hedging
*/
#include <pyqflib/pyutils.hpp>

#include <qflib/market/market.hpp>
#include <qflib/pricers/bsmcsimpledeltahedger.hpp>

using namespace std;

static
PyObject* pyQfBSHedge(PyObject* pyDummy, PyObject* pyArgs)
{
PY_BEGIN;

  PyObject* pyProductType(NULL);
  PyObject* pyPayoffType(NULL);
  PyObject* pyStrike(NULL);
  PyObject* pyTimeToExp(NULL);
  PyObject* pyYieldCurve(NULL);
  PyObject* pyDivYield(NULL);
  PyObject* pySpot(NULL);
  PyObject* pySimVol(NULL);
  PyObject* pyMarkVol(NULL);
  PyObject* pyMcParams(NULL);
  PyObject* pyHedgeFreq(NULL);
  PyObject* pyNPaths(NULL);
  PyObject* pyHistMin(NULL);
  PyObject* pyHistMax(NULL);
  PyObject* pyHistNBins(NULL);

  if (!PyArg_ParseTuple(pyArgs, "OOOOOOOOOOOOOOO",
      &pyProductType, &pyPayoffType, &pyStrike, &pyTimeToExp,
      &pyYieldCurve, &pyDivYield, &pySpot,
      &pySimVol, &pyMarkVol, &pyMcParams,
      &pyHedgeFreq, &pyNPaths,
      &pyHistMin, &pyHistMax, &pyHistNBins))
    return NULL;

  // Parse inputs
  std::string prodTypeStr = asString(pyProductType);
  std::transform(prodTypeStr.begin(), prodTypeStr.end(), prodTypeStr.begin(), ::toupper);
  qf::HedgeProductType productType;
  if (prodTypeStr == "EUROPEAN")
    productType = qf::HedgeProductType::EUROPEAN;
  else if (prodTypeStr == "DIGITAL")
    productType = qf::HedgeProductType::DIGITAL;
  else
    QF_ASSERT(0, "productType must be EUROPEAN or DIGITAL");

  int payoffType = asInt(pyPayoffType);
  double strike = asDouble(pyStrike);
  double timeToExp = asDouble(pyTimeToExp);

  std::string ycName = asString(pyYieldCurve);
  qf::SPtrYieldCurve spyc = qf::market().yieldCurves().get(ycName);
  QF_ASSERT(spyc, "error: yield curve " + ycName + " not found");

  double divYield = asDouble(pyDivYield);
  double spot = asDouble(pySpot);
  double simVol = asDouble(pySimVol);
  double markVol = asDouble(pyMarkVol);

  qf::McParams mcparams = asMcParams(pyMcParams);
  
  size_t hedgeFreq = static_cast<size_t>(asInt(pyHedgeFreq));
  unsigned long nPaths = static_cast<unsigned long>(asInt(pyNPaths));

  double histMin = asDouble(pyHistMin);
  double histMax = asDouble(pyHistMax);
  size_t histNBins = static_cast<size_t>(asInt(pyHistNBins));

  // Create bin boundaries
  qf::Vector binBoundaries(histNBins + 1);
  double binWidth = (histMax - histMin) / histNBins;
  for (size_t i = 0; i <= histNBins; ++i) {
    binBoundaries[i] = histMin + i * binWidth;
  }

  // Create statistics calculators
  qf::MeanVarCalculator<double*> meanVarCalc(1);
  qf::HistogramCalculator<double*> histCalc(1, binBoundaries);

  // Create hedger and run simulation
  qf::BsMcSimpleDeltaHedger hedger(productType, payoffType, strike, timeToExp,
                                    spyc, divYield, spot, simVol, markVol, mcparams);
  hedger.hedge(meanVarCalc, histCalc, hedgeFreq, nPaths);

  // Get results
  qf::Matrix meanVarResults = meanVarCalc.results();
  qf::Matrix histResults = histCalc.results();

  double mean = meanVarResults(0, 0);
  double variance = meanVarResults(1, 0);
  double stdDev = std::sqrt(variance);

  // Build histogram output: bin centers and counts
  qf::Vector binCenters(histNBins);
  qf::Vector counts(histNBins);
  for (size_t i = 0; i < histNBins; ++i) {
    binCenters[i] = (binBoundaries[i] + binBoundaries[i + 1]) / 2.0;
    counts[i] = histResults(i, 0);
  }

  // Create return dictionary
  PyObject* ret = PyDict_New();
  PyDict_SetItem(ret, asPyScalar("Mean"), asPyScalar(mean));
  PyDict_SetItem(ret, asPyScalar("StdDev"), asPyScalar(stdDev));
  PyDict_SetItem(ret, asPyScalar("Variance"), asPyScalar(variance));
  PyDict_SetItem(ret, asPyScalar("BinCenters"), asNumpy(binCenters));
  PyDict_SetItem(ret, asPyScalar("Counts"), asNumpy(counts));
  PyDict_SetItem(ret, asPyScalar("NPaths"), asPyScalar(static_cast<long>(nPaths)));

  return ret;

PY_END;
}