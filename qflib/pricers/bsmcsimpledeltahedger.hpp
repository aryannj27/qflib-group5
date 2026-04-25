/**
@file  bsmcsimpledeltahedger.hpp
@brief Delta hedging simulator for simple options in Black-Scholes model
*/

#pragma once

#include <qflib/defines.hpp>
#include <qflib/exception.hpp>
#include <qflib/math/matrix.hpp>
#include <qflib/market/yieldcurve.hpp>
#include <qflib/pricers/simplepricers.hpp>
#include <qflib/methods/montecarlo/mcparams.hpp>
#include <qflib/methods/montecarlo/pathgenerator.hpp>
#include <qflib/methods/montecarlo/eulerpathgenerator.hpp>
#include <qflib/math/stats/statisticscalculator.hpp>
#include <qflib/math/stats/meanvarcalculator.hpp>
#include <qflib/math/stats/histogramcalculator.hpp>

#include <cmath>

BEGIN_NAMESPACE(qf)

/** Product type for delta hedger */
enum class HedgeProductType
{
  EUROPEAN,
  DIGITAL
};

/** Monte Carlo Delta Hedging simulator for simple options.
    Simulates price paths using simVol and delta hedges using markVol.
*/
class BsMcSimpleDeltaHedger
{
public:
  /** Initializing ctor */
  BsMcSimpleDeltaHedger(HedgeProductType productType,
                        int payoffType,
                        double strike,
                        double timeToExp,
                        SPtrYieldCurve yieldCurve,
                        double divYield,
                        double spot,
                        double simVol,
                        double markVol,
                        McParams mcparams);

  /** Returns the number of P&L variables tracked */
  size_t nVariables() const { return 1; }

  /** Runs the hedging simulation and collects statistics */
  template<typename ITER>
  void hedge(StatisticsCalculator<ITER>& statsCalc,
             size_t hedgeFreq,
             unsigned long nPaths);

  /** Runs the hedging simulation with separate mean/var and histogram calculators */
  template<typename ITER1, typename ITER2>
  void hedge(MeanVarCalculator<ITER1>& meanVarCalc,
             HistogramCalculator<ITER2>& histCalc,
             size_t hedgeFreq,
             unsigned long nPaths);

protected:

  /** Processes one simulated path and returns the P&L */
  double processOnePath(Matrix& pricePath, Vector const& hedgeTimes);

  /** Computes option price using markVol */
  double optionPrice(double spot, double timeToExp) const;

  /** Computes option delta using markVol */
  double optionDelta(double spot, double timeToExp) const;

private:
  HedgeProductType productType_;
  int payoffType_;      // 1: call, -1: put
  double strike_;
  double timeToExp_;
  SPtrYieldCurve yieldCurve_;
  double divYield_;
  double spot_;
  double simVol_;
  double markVol_;
  McParams mcparams_;

  SPtrPathGenerator pathgen_;
  Vector drifts_;
  Vector stdevs_;
};

///////////////////////////////////////////////////////////////////////////////
// Inline definitions

inline
BsMcSimpleDeltaHedger::BsMcSimpleDeltaHedger(HedgeProductType productType,
                                              int payoffType,
                                              double strike,
                                              double timeToExp,
                                              SPtrYieldCurve yieldCurve,
                                              double divYield,
                                              double spot,
                                              double simVol,
                                              double markVol,
                                              McParams mcparams)
  : productType_(productType), payoffType_(payoffType), strike_(strike),
    timeToExp_(timeToExp), yieldCurve_(yieldCurve), divYield_(divYield),
    spot_(spot), simVol_(simVol), markVol_(markVol), mcparams_(mcparams)
{
  QF_ASSERT(payoffType == 1 || payoffType == -1, "payoffType must be 1 or -1");
  QF_ASSERT(strike > 0.0, "strike must be positive");
  QF_ASSERT(timeToExp > 0.0, "timeToExp must be positive");
  QF_ASSERT(spot > 0.0, "spot must be positive");
  QF_ASSERT(simVol >= 0.0, "simVol must be non-negative");
  QF_ASSERT(markVol >= 0.0, "markVol must be non-negative");
}

inline
double BsMcSimpleDeltaHedger::optionPrice(double spot, double timeToExp) const
{
  if (timeToExp <= 0.0) {
    // At expiration, return intrinsic value
    if (productType_ == HedgeProductType::EUROPEAN) {
      double intrinsic = payoffType_ == 1 ? 
        std::max(spot - strike_, 0.0) : std::max(strike_ - spot, 0.0);
      return intrinsic;
    } else {
      // Digital
      if (payoffType_ == 1)
        return spot >= strike_ ? 1.0 : 0.0;
      else
        return spot < strike_ ? 1.0 : 0.0;
    }
  }
  
  double rate = yieldCurve_->spotRate(timeToExp);
  if (productType_ == HedgeProductType::EUROPEAN) {
    return europeanOptionBS(payoffType_, spot, strike_, timeToExp, rate, divYield_, markVol_)[0];
  } else {
    return digitalOptionBS(payoffType_, spot, strike_, timeToExp, rate, divYield_, markVol_)[0];
  }
}

inline
double BsMcSimpleDeltaHedger::optionDelta(double spot, double timeToExp) const
{
  if (timeToExp <= 0.0) {
    return 0.0;  // At expiration, delta is 0 (no more hedging needed)
  }
  
  double rate = yieldCurve_->spotRate(timeToExp);
  if (productType_ == HedgeProductType::EUROPEAN) {
    return europeanOptionBS(payoffType_, spot, strike_, timeToExp, rate, divYield_, markVol_)[1];
  } else {
    return digitalOptionBS(payoffType_, spot, strike_, timeToExp, rate, divYield_, markVol_)[1];
  }
}

inline
double BsMcSimpleDeltaHedger::processOnePath(Matrix& pricePath, Vector const& hedgeTimes)
{
  size_t nSteps = hedgeTimes.size();
  
  // Initial setup at t=0
  double S0 = spot_;
  double T = timeToExp_;
  double rate = yieldCurve_->spotRate(T);
  
  // Buy option at markVol price
  double optionPremium = optionPrice(S0, T);
  
  // Initial delta hedge
  double delta = optionDelta(S0, T);
  
  // Cash account: borrow to buy option and set up hedge
  // We own the option (+optionPremium value) and delta shares (+delta*S0 value)
  // We borrowed (optionPremium + delta*S0) to finance this
  double cash = -optionPremium - delta * S0;
  double currentDelta = delta;
  double currentSpot = S0;
  double currentTime = 0.0;
  
  // Process each hedge time
  for (size_t i = 0; i < nSteps; ++i) {
    double nextTime = hedgeTimes[i];
    double dt = nextTime - currentTime;
    double nextSpot = pricePath(i, 0);
    
    // Cash grows at risk-free rate
    double fwdRate = yieldCurve_->fwdRate(currentTime, nextTime);
    cash *= std::exp(fwdRate * dt);
    
    // Compute new delta and rebalance
    double timeRemaining = T - nextTime;
    double newDelta = optionDelta(nextSpot, timeRemaining);
    
    // Adjust stock position
    double deltaChange = newDelta - currentDelta;
    cash -= deltaChange * nextSpot;
    
    currentDelta = newDelta;
    currentSpot = nextSpot;
    currentTime = nextTime;
  }
  
  // At expiration: liquidate position
  double finalSpot = pricePath(nSteps - 1, 0);
  
  // Sell all shares
  cash += currentDelta * finalSpot;
  
  // Receive option payoff
  double payoff;
  if (productType_ == HedgeProductType::EUROPEAN) {
    if (payoffType_ == 1)
      payoff = std::max(finalSpot - strike_, 0.0);
    else
      payoff = std::max(strike_ - finalSpot, 0.0);
  } else {
    // Digital
    if (payoffType_ == 1)
      payoff = finalSpot >= strike_ ? 1.0 : 0.0;
    else
      payoff = finalSpot < strike_ ? 1.0 : 0.0;
  }
  cash += payoff;
  
  // Final P&L is the cash account value
  return cash;
}

template<typename ITER>
void BsMcSimpleDeltaHedger::hedge(StatisticsCalculator<ITER>& statsCalc,
                                   size_t hedgeFreq,
                                   unsigned long nPaths)
{
  QF_ASSERT(hedgeFreq > 0, "hedgeFreq must be positive");
  QF_ASSERT(statsCalc.nVariables() == nVariables(), "stats calculator must track 1 variable");
  
  // Create hedge times
  size_t nSteps = static_cast<size_t>(std::ceil(timeToExp_ * hedgeFreq));
  double dt = timeToExp_ / nSteps;
  Vector hedgeTimes(nSteps);
  for (size_t i = 0; i < nSteps; ++i) {
    hedgeTimes[i] = (i + 1) * dt;
  }
  // Make sure last time is exactly timeToExp_
  hedgeTimes[nSteps - 1] = timeToExp_;
  
  // Create path generator
  if (mcparams_.pathGenType == McParams::PathGenType::EULER) {
    if (mcparams_.urngType == McParams::UrngType::MINSTDRAND)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngMinStdRand>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else if (mcparams_.urngType == McParams::UrngType::MT19937)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngMt19937>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else if (mcparams_.urngType == McParams::UrngType::RANLUX3)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngRanLux3>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else if (mcparams_.urngType == McParams::UrngType::RANLUX4)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngRanLux4>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else
      QF_ASSERT(0, "unknown urng type!");
  }
  else
    QF_ASSERT(0, "unknown path generator type!");
  
  // Pre-compute drifts and stdevs for simulation (using simVol)
  drifts_.resize(nSteps);
  stdevs_.resize(nSteps);
  double t1 = 0.0;
  for (size_t i = 0; i < nSteps; ++i) {
    double t2 = hedgeTimes[i];
    double var = simVol_ * simVol_ * (t2 - t1);
    stdevs_[i] = std::sqrt(var);
    double fwdRate = yieldCurve_->fwdRate(t1, t2);
    drifts_[i] = (fwdRate - divYield_) * (t2 - t1) - 0.5 * var;
    t1 = t2;
  }
  
  // Create price path matrix
  Matrix pricePath(nSteps, 1);
  
  // Run simulation
  for (unsigned long p = 0; p < nPaths; ++p) {
    // Generate price path using simVol
    pathgen_->next(pricePath);
    double spot = spot_;
    for (size_t i = 0; i < nSteps; ++i) {
      double normalDeviate = pricePath(i, 0);
      pricePath(i, 0) = spot * std::exp(drifts_[i] + stdevs_[i] * normalDeviate);
      spot = pricePath(i, 0);
    }
    
    // Process path and get P&L
    double pnl = processOnePath(pricePath, hedgeTimes);
    statsCalc.addSample(&pnl, &pnl + 1);
  }
}

template<typename ITER1, typename ITER2>
void BsMcSimpleDeltaHedger::hedge(MeanVarCalculator<ITER1>& meanVarCalc,
                                   HistogramCalculator<ITER2>& histCalc,
                                   size_t hedgeFreq,
                                   unsigned long nPaths)
{
  QF_ASSERT(hedgeFreq > 0, "hedgeFreq must be positive");
  QF_ASSERT(meanVarCalc.nVariables() == nVariables(), "mean/var calculator must track 1 variable");
  QF_ASSERT(histCalc.nVariables() == nVariables(), "histogram calculator must track 1 variable");
  
  // Create hedge times
  size_t nSteps = static_cast<size_t>(std::ceil(timeToExp_ * hedgeFreq));
  double dt = timeToExp_ / nSteps;
  Vector hedgeTimes(nSteps);
  for (size_t i = 0; i < nSteps; ++i) {
    hedgeTimes[i] = (i + 1) * dt;
  }
  hedgeTimes[nSteps - 1] = timeToExp_;
  
  // Create path generator
  if (mcparams_.pathGenType == McParams::PathGenType::EULER) {
    if (mcparams_.urngType == McParams::UrngType::MINSTDRAND)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngMinStdRand>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else if (mcparams_.urngType == McParams::UrngType::MT19937)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngMt19937>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else if (mcparams_.urngType == McParams::UrngType::RANLUX3)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngRanLux3>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else if (mcparams_.urngType == McParams::UrngType::RANLUX4)
      pathgen_ = SPtrPathGenerator(new EulerPathGenerator<NormalRngRanLux4>(
          hedgeTimes.begin(), hedgeTimes.end(), 1));
    else
      QF_ASSERT(0, "unknown urng type!");
  }
  else
    QF_ASSERT(0, "unknown path generator type!");
  
  // Pre-compute drifts and stdevs
  drifts_.resize(nSteps);
  stdevs_.resize(nSteps);
  double t1 = 0.0;
  for (size_t i = 0; i < nSteps; ++i) {
    double t2 = hedgeTimes[i];
    double var = simVol_ * simVol_ * (t2 - t1);
    stdevs_[i] = std::sqrt(var);
    double fwdRate = yieldCurve_->fwdRate(t1, t2);
    drifts_[i] = (fwdRate - divYield_) * (t2 - t1) - 0.5 * var;
    t1 = t2;
  }
  
  Matrix pricePath(nSteps, 1);
  
  for (unsigned long p = 0; p < nPaths; ++p) {
    pathgen_->next(pricePath);
    double spot = spot_;
    for (size_t i = 0; i < nSteps; ++i) {
      double normalDeviate = pricePath(i, 0);
      pricePath(i, 0) = spot * std::exp(drifts_[i] + stdevs_[i] * normalDeviate);
      spot = pricePath(i, 0);
    }
    
    double pnl = processOnePath(pricePath, hedgeTimes);
    meanVarCalc.addSample(&pnl, &pnl + 1);
    histCalc.addSample(&pnl, &pnl + 1);
  }
}

END_NAMESPACE(qf)