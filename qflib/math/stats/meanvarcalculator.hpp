/**
@file  meanvarcalculator.hpp
@brief Calculates the mean and variance of a set of samples
*/

#pragma once

#include <qflib/math/stats/statisticscalculator.hpp>
#include <qflib/exception.hpp>

BEGIN_NAMESPACE(qf)

/** Statistics calculator base class */
template <typename ITER>
class MeanVarCalculator : public StatisticsCalculator<ITER>
{
public:

  MeanVarCalculator(size_t nvars);

  virtual ~MeanVarCalculator() {}

  virtual void addSample(ITER begin, ITER end) override;

  virtual void reset() override;

  virtual Matrix const & results() override;

protected:

  // state
  Vector runningSum_;
  Vector runningSum2_;

};

///////////////////////////////////////////////////////////////////////////////
// Inline definitions

template <typename ITER>
MeanVarCalculator<ITER>::MeanVarCalculator(size_t nvars)
  : StatisticsCalculator<ITER>(nvars, 2), runningSum_(nvars), runningSum2_(nvars)
{
  for (size_t j = 0; j < nvars; ++j) {
    runningSum2_(j) = runningSum_(j) = 0.0;
  }
}

template <typename ITER>
void MeanVarCalculator<ITER>::addSample(ITER begin, ITER end)
{
  size_t nvars = this->nVariables();
  QF_ASSERT(static_cast<size_t>(end - begin) == nvars, "missing variable values!");

  ITER it = begin;
  for (size_t j = 0; j < nvars; ++j, ++it) {
    runningSum_(j) += *it;
    runningSum2_(j) += (*it) * (*it);
  }

  ++(this->nsamples_);
}

template <typename ITER>
Matrix const & MeanVarCalculator<ITER>::results()
{
  size_t nvars = this->nVariables();
  for (size_t j = 0; j < nvars; ++j) {
    this->results_(0, j) = runningSum_(j) / this->nsamples_;
    double mean = this->results_(0, j);
    this->results_(1, j) = runningSum2_(j) / this->nsamples_ - mean * mean;
    this->results_(1, j) *= this->nsamples_;
    this->results_(1, j) /= (this->nsamples_ - 1);
  }

  return this->results_;
}

template <typename ITER>
void MeanVarCalculator<ITER>::reset()
{
  StatisticsCalculator<ITER>::reset();
  size_t nvars = this->nVariables();
  for (size_t j = 0; j < nvars; ++j) {
    runningSum_(j) = 0.0;
    runningSum2_(j) = 0.0;
  }
}

END_NAMESPACE(qf)