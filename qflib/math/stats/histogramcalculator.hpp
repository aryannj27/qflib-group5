/**
@file  histogramcalculator.hpp
@brief Calculates the histogram of a set of samples
*/

#pragma once

#include <qflib/math/stats/statisticscalculator.hpp>
#include <qflib/exception.hpp>

BEGIN_NAMESPACE(qf)

/** Histogram calculator class */
template <typename ITER>
class HistogramCalculator : public StatisticsCalculator<ITER>
{
public:

  /** Constructor taking bin boundaries */
  HistogramCalculator(size_t nvars, Vector const& binBoundaries);

  virtual ~HistogramCalculator() {}

  virtual void addSample(ITER begin, ITER end) override;

  virtual void reset() override;

  virtual Matrix const& results() override;

  /** Returns the bin boundaries */
  Vector const& binBoundaries() const { return binBoundaries_; }

  /** Returns the number of bins */
  size_t nBins() const { return binBoundaries_.size() - 1; }

protected:

  // state
  Vector binBoundaries_;  // bin boundaries (nbins + 1 values)
  Matrix counts_;         // frequency counts: rows = bins, cols = variables

};

///////////////////////////////////////////////////////////////////////////////
// Inline definitions

template <typename ITER>
HistogramCalculator<ITER>::HistogramCalculator(size_t nvars, Vector const& binBoundaries)
  : StatisticsCalculator<ITER>(nvars, binBoundaries.size() - 1),
    binBoundaries_(binBoundaries),
    counts_(binBoundaries.size() - 1, nvars)
{
  QF_ASSERT(binBoundaries.size() >= 2, "need at least 2 bin boundaries!");
  // Check that boundaries are in increasing order
  for (size_t i = 1; i < binBoundaries.size(); ++i) {
    QF_ASSERT(binBoundaries[i] > binBoundaries[i-1], "bin boundaries must be increasing!");
  }
  // Initialize counts to zero
  for (size_t i = 0; i < counts_.n_rows; ++i) {
    for (size_t j = 0; j < counts_.n_cols; ++j) {
      counts_(i, j) = 0.0;
    }
  }
}

template <typename ITER>
void HistogramCalculator<ITER>::addSample(ITER begin, ITER end)
{
  size_t nvars = this->nVariables();
  QF_ASSERT(static_cast<size_t>(end - begin) == nvars, "missing variable values!");

  ITER it = begin;
  for (size_t j = 0; j < nvars; ++j, ++it) {
    double val = *it;
    // Find the bin for this value
    for (size_t i = 0; i < nBins(); ++i) {
      if (val >= binBoundaries_[i] && val < binBoundaries_[i + 1]) {
        counts_(i, j) += 1.0;
        break;
      }
      // Handle the last bin (include right boundary)
      if (i == nBins() - 1 && val >= binBoundaries_[i] && val <= binBoundaries_[i + 1]) {
        counts_(i, j) += 1.0;
      }
    }
  }

  ++(this->nsamples_);
}

template <typename ITER>
Matrix const& HistogramCalculator<ITER>::results()
{
  // Copy counts to results
  for (size_t i = 0; i < counts_.n_rows; ++i) {
    for (size_t j = 0; j < counts_.n_cols; ++j) {
      this->results_(i, j) = counts_(i, j);
    }
  }
  return this->results_;
}

template <typename ITER>
void HistogramCalculator<ITER>::reset()
{
  StatisticsCalculator<ITER>::reset();
  for (size_t i = 0; i < counts_.n_rows; ++i) {
    for (size_t j = 0; j < counts_.n_cols; ++j) {
      counts_(i, j) = 0.0;
    }
  }
}

END_NAMESPACE(qf)