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
#ifndef ALICEO2_FOCAL_HCALSIMPARAM_H_
#define ALICEO2_FOCAL_HCALSIMPARAM_H_

#include <iosfwd>
#include <string>
#include "CommonUtils/ConfigurableParam.h"
#include "CommonUtils/ConfigurableParamHelper.h"
#include "Rtypes.h"

namespace o2
{
namespace focal
{
/// \class HCALSimParam
/// \brief FOCAL-H (HCAL) simulation parameters: fibre, SiPM, H2GCROC
/// \ingroup FOCALsimulation

// Source of some defaults in the comments: "placeholder"s are not final, to be replaced by the HCAL settings/calibration (in progress)
// Many parameters are currently placeholders, put in to allow for testing of other classes as they are developed

class HCALSimParam : public o2::conf::ConfigurableParamHelper<HCALSimParam>
{
 public:
  ~HCALSimParam() override = default;

  void PrintStream(std::ostream& stream) const;

  // Fibre (applied at hit level in Detector::ProcessHitsHCAL)
  bool mApplyBirks{false};      // apply Birks' law at hit level
  float mBirksConstant{0.0126}; // Birks constant kB (cm/MeV) - polystyrene 0.126 mm/MeV
  float mAttenuationLength{0.}; // fibre attenuation length (cm), 0 = off - local sim uses 270 cm currently
  float mFibreLightSpeed{0.};   // speed of light in the fibre (cm/ns), 0 = off - placeholder, check the exact value

  // SiPM (using datasheet for Hamamatsu S14160-6010PS)
  float mPhotoelectronsPerMeV{46.}; // mean p.e. per MeV of visible energy - placeholder
  int mSiPMPixels{359011};          // number of microcells - datasheet
  float mSiPMGain{1.8e5};           // electrons per fired pixel - datasheet at Vbr + 5 V, investigating
  float mSiPMCrosstalk{0.01};       // optical crosstalk probability - datasheet, < 1 % (upper bound), needs further investigation
  float mDarkCountRate{3.e6};       // dark count rate (Hz) - datasheet
  float mIntegrationWindow{25.};    // window in which dark counts add to the signal (ns)
  float mBoardCrosstalk{0.};        // fraction of mu leaking to each of the 4 neighbouring towers - currently placeholder 0, needs lab tests
  float mDistToSiPM{0.5};           // distance in cm from the end of HCAL to the SiPM - placeholder, check the exact distance

  // Pulse shape, single collision
  float mPulseRiseTime{15.}; // SiPM pulse rise time (ns) - local sim, investiagion continuing
  float mPulseFallTime{80.}; // SiPM pulse fall time (ns) - local sim, investiagion continuing

  // H2GCROC
  float mConveyorGain{0.025};      // current-conveyor attenuation (0.025-0.375) - placeholder from H2GCROC3b datasheet
  float mTOTTransitionLow{0.5f};   // end of the TOT low range (pC) - placeholder from FOCAL-E
  float mTOTTransitionHigh{2.0f};  // start of the TOT high range (pC) - placeholder from FOCAL-E
  float mNoiseADC{1.4f};           // incoherent noise per channel (ADC) - placeholder, TDR (about 1/730 of the ADC range)
  float mCMNADC{0.f};              // common-mode noise per chip half (ADC) - placeholder
  float mTOTSmear{2.0f};           // TOT resolution (TOT units) - placeholder
  float mTOAThreshold{0.002f};     // TOA fires above this charge at the preamplifier (pC) - placeholder
  bool mReadoutAllChannels{false}; // read out all towers, also empty ones (pedestal + noise) - TODO: not used yet in HCALDigitizer
  bool mUseBadChannels{false};     // apply a bad-channel map - not implemented yet

  // H2GCROC calibration (FOCAL-E pads files for now, to be replaced by HCAL DAC scans)
  std::string mCalibFileLowRange{"${O2_ROOT}/share/Detectors/FOC/simulation/data/FOCALEPads_Calibration_20230208.txt"};
  std::string mCalibFileHighRange{"${O2_ROOT}/share/Detectors/FOC/simulation/data/calib_highinjection_pdfextracted.txt"};
  int mNAsics{18};    // number of ASICs in the calibration files - FOCAL-E test-beam 2023 setup
  int mNChannels{72}; // channels per ASIC
  int mADCMax{1023};  // 10-bit ADC
  int mTOTMax{4095};  // 12-bit TOT

  // sanity windows for the calibration fits (from the FOCAL-E test-beam analysis)
  float mADCSlopeMin{2500.f};
  float mADCSlopeMax{4500.f};
  float mTOTSlopeMin{200.f};
  float mTOTSlopeMax{550.f};
  float mTOTSlopeHighRangeMin{150.f};
  float mTOTSlopeHighRangeMax{300.f};
  float mTOTLowFitMin{0.05f}; // min. value for start of ToT range
  double mTOTHighRangeDefaultSlope{260.};
  double mTOTHighRangeDefaultConst{100.};
  float mTOTBadHalfFraction{0.75f}; // fraction of channels with a bad ToT fit at which the whole half's ToT is flagged (dead ToT half)

  // Mapping file
  std::string mMappingFile{"${O2_ROOT}/share/Detectors/FOC/files/example.map"}; // July 2026 HCAL test-beam mapping, row/col convention to be confirmed
  bool mUseTestBeamMapping{false};                                              // true: towers from mMappingFile only; false: all towers mapped from the tower index (placeholder)

  // Output
  bool mDebugStream{false}; // write focalhdigitsDebug.root (one entry per digitized tower)

  O2ParamDef(HCALSimParam, "FOCALHSimParam");
};

std::ostream& operator<<(std::ostream& stream, const HCALSimParam& s);

} // namespace focal

namespace framework
{
template <typename T>
struct is_messageable;
template <>
struct is_messageable<o2::focal::HCALSimParam> : std::true_type {
};
} // namespace framework

} // namespace o2

#endif
