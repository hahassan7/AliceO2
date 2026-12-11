// Copyright 2019-2020 CERN and copyright holders of ALICE O2.
// See https://alice-o2.web.cern.ch/copyright for details of the copyright holders.
// All rights not expressly granted are reserved.
//
// This software is distributed under the terms of the GNU General Public
// License v3 (GPL Version 3), copied verbatim in the file "COPYING".
//
// In applying this license CERN does not waive the privileges and immunities
// granted to it by virtue of its status as an Intergovernmental Organization
// or submit itself to any jurisdiction.

#ifndef ALICEO2_FOCAL_HGCROCRESPONSE_H_
#define ALICEO2_FOCAL_HGCROCRESPONSE_H_

#include <vector>
#include <string>
#include <cstdint>

class TRandom;

namespace o2
{
namespace focal
{

class Geometry;

class HgcrocResponse
{
 public:
  // container for the calibration parameters per calibration channel
  struct ChannelCalib {
    double adcConst = 0;          // ADC fit constant
    double adcSlope = 0;          // ADC fit slope
    double adcLowerFitRange = 0;  // lower bound (in pC) for ADC fit
    double adcHigherFitRange = 0; // upper bound (in pC) for ADC fit
    double totConst = 0;          // ToT fit constant for low range fit
    double totSlope = 0;          // ToT fit slope for low range fit
    double totLowerFitRange = 0;  // lower bound (in pC) for ToT fit
    double totHigherFitRange = 0; // upper bound (in pC) for ToT fit
    double totConstHigh = 0;      // ToT fit constant for high range fit
    double totSlopeHigh = 0;      // ToT fit slope for high range fit

    // derived parameters (computed from the above)
    double gain = 0;      // ADC counts per pC
    double qLin = 0;      // end of the linear ADC range
    double adcMargin = 0; // ADC counts left above the linear range
    double qSat = 0;      // charge at which ADC reaches ADC max
    double qTOT = 0;      // charge at which TOT starts

    bool seenLow = false, seenHigh = false; // calibration found in each file
    uint8_t badFitMask = 0;                 // which groups of fit parameters are bad (replaced by mean of good channels)
  };

  // bits used to set ChannelCalib::badFitMask, one per group of fit parameters
  enum BadCalibBits : uint8_t {
    BadADCFit = 1 << 0,
    BadTOTLowFit = 1 << 1,
    BadTOTHighFit = 1 << 2
  };

  // container for config. parameters imported from PadSimParam or HCALSimParam
  struct Config {
    int mNAsics{0};
    int mNChannels{0};
    int mADCMax{0};
    int mTOTMax{0};
    float mNoiseADC{0.f};
    float mCMNADC{0.f};
    float mTOTSmear{0.f};
    float mTOAThreshold{0.f};
    float mTOTTransitionLow{0.f};
    float mTOTTransitionHigh{0.f};
    float mADCSlopeMin{0.f};
    float mADCSlopeMax{0.f};
    float mTOTSlopeMin{0.f};
    float mTOTSlopeMax{0.f};
    float mTOTSlopeHighRangeMin{0.f};
    float mTOTSlopeHighRangeMax{0.f};
    float mTOTLowFitMin{0.f};
    double mTOTHighRangeDefaultSlope{0.};
    double mTOTHighRangeDefaultConst{0.};
    float mTOTBadHalfFraction{0.f};
    std::string mCalibFileLowRange;
    std::string mCalibFileHighRange;
    std::string mMappingFile;
  };

  struct ChannelAddress {
    int tbASIC = -1;   // test-beam ASIC for the channel
    int channel = -1;  // channel number within test-beam ASIC
    int cmnIndex = -1; // index into mCommonModeNoise: 2 * sensorIndex + half
  };

  struct ChannelData {
    int adc = 0;
    int tot = 0;             // 0 = no ToT, otherwise 1 <= ToT <= 4095 (4095 = overflow)
    int toa = 0;             // for now, ToA = 1 if above threshold, 0 otherwise
    uint8_t flags = 0;       // bit 0: ToT present, bit 1: ADC saturated
    double noisyCharge = 0.; // charge + noise used in the calculations, for debugging
  };

  enum ResponseFlags : uint8_t {
    kTOTPresent = 1 << 0,  // ToT present (tot > 0)
    kADCSaturated = 1 << 1 // ADC saturated without ToT (adc == ADC max and tot == 0)
  };

  template <typename SimParam>
  void init(const SimParam& pars, const Geometry& geometry);
  void startCollision();
  ChannelData simulateResponse(int index, double charge); // charge -> (ADC, ToT, ToA, flag, noisyCharge) for channel index
  double getCharge(int index, int adc, int tot) const;    // (adc, tot) -> charge in pC for channel index;
                                                          // lower limit if ADC saturated without ToT, or ToT overflow

  bool isInitialized() const { return mInitialized; }
  bool isCollisionStarted() const { return mIsCollisionStarted; }
  const std::vector<std::vector<ChannelCalib>>& getCalibParams() const { return mCalibParams; }
  const Config& getConfig() const { return mConfig; }
  const std::vector<double>& getCommonModeNoise() const { return mCommonModeNoise; }
  const std::vector<ChannelAddress>& getChannelLookup() const { return mChannelLookup; }
  TRandom* getRandomGenerator() const;
  void setRandomGenerator(TRandom* randomGenerator) { mRandomGenerator = randomGenerator; }

 private:
  void loadCalibLowRange(const std::string& filepath);
  void loadCalibHighRange(const std::string& filepath);
  void validateCalibParams();
  void flagDeadTOTHalves();
  void regularizeBadCalibParams();
  void computeDerivedParams();
  int buildPadChannelLookup(const Geometry& geometry);
  int buildHCALChannelLookup(const Geometry& geometry);
  int simulateADC(int tbASIC, int channel, double charge, double cmn);
  int simulateTOT(int tbASIC, int channel, double charge);
  int simulateTOA(double charge);

  std::vector<std::vector<ChannelCalib>> mCalibParams; //! calibration constants per (test-beam ASIC, channel)
  Config mConfig;                                      //! configuration imported from PadSimParam or HCALSimParam in init()
  TRandom* mRandomGenerator = nullptr;                 //! not owned, may be null: always use getRandomGenerator() (falls back to gRandom if not set)
  std::vector<double> mCommonModeNoise;                //! one value per (ASIC, half), drawn in startCollision()
  std::vector<ChannelAddress> mChannelLookup;          //! index -> (calibration ASIC, channel, mCommonModeNoise index)
  bool mInitialized = false;                           //! init() has been called
  bool mIsCollisionStarted = false;                    //! startCollision() called since init()
};

} // namespace focal
} // namespace o2

#endif
