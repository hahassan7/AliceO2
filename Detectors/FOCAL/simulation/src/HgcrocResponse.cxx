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

#include "FOCALSimulation/HgcrocResponse.h"
#include "FOCALBase/Geometry.h"
#include "FOCALSimulation/PadSimParam.h"
#include "FOCALSimulation/HCALSimParam.h"
#include "FOCALReconstruction/PadMapper.h"
#include "FOCALReconstruction/HCALMapper.h"
#include "FOCALBase/PadIndex.h"
#include "DataFormatsFOCAL/Digit.h"
#include "DataFormatsFOCAL/Constants.h"
#include <fairlogger/Logger.h>
#include <TSystem.h>
#include <TString.h>
#include <TRandom.h>

#include <fstream>
#include <sstream>
#include <filesystem>
#include <type_traits>
#include <algorithm>
#include <cmath>

namespace o2
{
namespace focal
{

TRandom* HgcrocResponse::getRandomGenerator() const
{
  // if mRandomGenerator was set, use it; else, default to gRandom:
  return mRandomGenerator ? mRandomGenerator : gRandom;
}

template <typename SimParam>
void HgcrocResponse::init(const SimParam& pars, const Geometry& geometry)
{
  mInitialized = false;

  // loading config from SimParam class for pads or HCAL
  mConfig.mNAsics = pars.mNAsics;
  mConfig.mNChannels = pars.mNChannels;
  mConfig.mADCMax = pars.mADCMax;
  mConfig.mTOTMax = pars.mTOTMax;
  mConfig.mNoiseADC = pars.mNoiseADC;
  mConfig.mCMNADC = pars.mCMNADC;
  mConfig.mTOTSmear = pars.mTOTSmear;
  mConfig.mTOAThreshold = pars.mTOAThreshold;
  mConfig.mTOTTransitionLow = pars.mTOTTransitionLow;
  mConfig.mTOTTransitionHigh = pars.mTOTTransitionHigh;
  mConfig.mADCSlopeMin = pars.mADCSlopeMin;
  mConfig.mADCSlopeMax = pars.mADCSlopeMax;
  mConfig.mTOTSlopeMin = pars.mTOTSlopeMin;
  mConfig.mTOTSlopeMax = pars.mTOTSlopeMax;
  mConfig.mTOTSlopeHighRangeMin = pars.mTOTSlopeHighRangeMin;
  mConfig.mTOTSlopeHighRangeMax = pars.mTOTSlopeHighRangeMax;
  mConfig.mTOTLowFitMin = pars.mTOTLowFitMin;
  mConfig.mTOTHighRangeDefaultSlope = pars.mTOTHighRangeDefaultSlope;
  mConfig.mTOTHighRangeDefaultConst = pars.mTOTHighRangeDefaultConst;
  mConfig.mCalibFileLowRange = pars.mCalibFileLowRange;
  mConfig.mCalibFileHighRange = pars.mCalibFileHighRange;
  mConfig.mTOTBadHalfFraction = pars.mTOTBadHalfFraction;

  if (mConfig.mNAsics <= 0 || mConfig.mNChannels <= 0) {
    LOG(fatal) << "focal::HgcrocResponse: number of ASICs and channels must be positive";
  }
  if (mConfig.mNChannels % 2 != 0) {
    LOG(fatal) << "focal::HgcrocResponse: number of channels per ASIC must be even (the ASIC is split in two halves)";
  }

  TString lowRangeCalibData = mConfig.mCalibFileLowRange;
  gSystem->ExpandPathName(lowRangeCalibData);
  TString highRangeCalibData = mConfig.mCalibFileHighRange;
  gSystem->ExpandPathName(highRangeCalibData);

  // sizing calibration array
  mCalibParams.assign(mConfig.mNAsics, std::vector<ChannelCalib>(mConfig.mNChannels));

  // loading and processing channel calibrations
  loadCalibLowRange(lowRangeCalibData.Data());
  loadCalibHighRange(highRangeCalibData.Data());
  validateCalibParams();
  flagDeadTOTHalves();
  regularizeBadCalibParams();
  computeDerivedParams();

  // filling mChannelLookup
  int nCMNGroups = 0;
  if constexpr (std::is_same_v<SimParam, PadSimParam>) {
    nCMNGroups = buildPadChannelLookup(geometry);
  } else if constexpr (std::is_same_v<SimParam, HCALSimParam>) {
    mConfig.mMappingFile = pars.mMappingFile; // load HCAL mapping file from HCALSimParam
    mConfig.mUseTestBeamMapping = pars.mUseTestBeamMapping;
    nCMNGroups = buildHCALChannelLookup(geometry);
  }

  // sizing mCommonModeNoise array
  mCommonModeNoise.assign(nCMNGroups, 0.);
  mIsCollisionStarted = false;

  mInitialized = true;
}

template void HgcrocResponse::init<PadSimParam>(const PadSimParam&, const Geometry&);
// add HCAL here once it provides the same parameters, and implement buildHCALChannelLookup()
template void HgcrocResponse::init<HCALSimParam>(const HCALSimParam&, const Geometry&);

void HgcrocResponse::loadCalibLowRange(const std::string& filepath)
{
  std::ifstream in(filepath);
  std::string line;

  if (!in) {
    LOG(fatal) << "focal::HgcrocResponse: cannot read calibration file: " << filepath;
  }

  LOG(debug) << "focal::HgcrocResponse: reading calibration file: " << filepath;

  int asic, ch;
  double adcLowerFitRange, adcHigherFitRange, adcConst, adcSlope, totLowerFitRange, totHigherFitRange, totConst, totSlope;
  int lineNum = 0;

  while (std::getline(in, line)) {
    ++lineNum;
    if (line.empty()) {
      continue;
    }

    std::istringstream ss(line);

    if (!(ss >> asic >> ch >> adcLowerFitRange >> adcHigherFitRange >> adcConst >> adcSlope >> totLowerFitRange >> totHigherFitRange >> totConst >> totSlope)) {
      LOG(fatal) << "focal::HgcrocResponse: " << std::filesystem::path(filepath).filename().string() << ":"
                 << lineNum << ": error parsing line";
    }
    if ((asic < 0) || (asic > mConfig.mNAsics - 1) || (ch < 0) || (ch > mConfig.mNChannels - 1)) {
      LOG(fatal) << "focal::HgcrocResponse: " << std::filesystem::path(filepath).filename().string() << ":"
                 << lineNum << ": out of range entry for ASIC " << asic << " channel " << ch;
    }
    if (mCalibParams[asic][ch].seenLow) {
      LOG(fatal) << "focal::HgcrocResponse: ASIC " << asic << " channel " << ch
                 << " has received more than one calibration entry from " << std::filesystem::path(filepath).filename().string();
    }

    mCalibParams[asic][ch].adcLowerFitRange = adcLowerFitRange;
    mCalibParams[asic][ch].adcHigherFitRange = adcHigherFitRange;
    mCalibParams[asic][ch].adcConst = adcConst;
    mCalibParams[asic][ch].adcSlope = adcSlope;
    mCalibParams[asic][ch].totLowerFitRange = totLowerFitRange;
    mCalibParams[asic][ch].totHigherFitRange = totHigherFitRange;
    mCalibParams[asic][ch].totConst = totConst;
    mCalibParams[asic][ch].totSlope = totSlope;
    mCalibParams[asic][ch].seenLow = true;
  }
}

void HgcrocResponse::loadCalibHighRange(const std::string& filepath)
{
  std::ifstream in(filepath);
  std::string line;

  if (!in) {
    LOG(fatal) << "focal::HgcrocResponse: cannot read calibration file: " << filepath;
  }

  LOG(debug) << "focal::HgcrocResponse: reading calibration file: " << filepath;

  int asic, ch;
  double totConstHigh, totSlopeHigh;
  int lineNum = 0;

  while (std::getline(in, line)) {
    ++lineNum;
    if (line.empty()) {
      continue;
    }

    std::istringstream ss(line);

    if (!(ss >> asic >> ch >> totSlopeHigh >> totConstHigh)) {
      LOG(fatal) << "focal::HgcrocResponse: " << std::filesystem::path(filepath).filename().string() << ":"
                 << lineNum << ": error parsing line";
    }
    if ((asic < 0) || (asic > mConfig.mNAsics - 1) || (ch < 0) || (ch > mConfig.mNChannels - 1)) {
      LOG(fatal) << "focal::HgcrocResponse: " << std::filesystem::path(filepath).filename().string() << ":"
                 << lineNum << ": out of range entry for ASIC " << asic << " channel " << ch;
    }
    if (mCalibParams[asic][ch].seenHigh) {
      LOG(fatal) << "focal::HgcrocResponse: ASIC " << asic << " channel " << ch
                 << " has received more than one calibration entry from " << std::filesystem::path(filepath).filename().string();
    }

    mCalibParams[asic][ch].totConstHigh = totConstHigh;
    mCalibParams[asic][ch].totSlopeHigh = totSlopeHigh;
    mCalibParams[asic][ch].seenHigh = true;
  }
}

// validates whether calibration parameters are valid or nonsense and sets badFitMask accordingly
void HgcrocResponse::validateCalibParams()
{
  int nMissingLow = 0, nMissingHigh = 0, nBadADC = 0, nBadTOTLow = 0, nBadTOTHigh = 0;
  std::ostringstream logMissingLow, logMissingHigh, logBadADC, logBadTOTLow, logBadTOTHigh;

  for (int asic = 0; asic < mConfig.mNAsics; ++asic) {
    for (int ch = 0; ch < mConfig.mNChannels; ++ch) {
      auto& c = mCalibParams[asic][ch];
      c.badFitMask = 0;

      if (!c.seenLow) {
        c.badFitMask |= BadADCFit | BadTOTLowFit;
        nMissingLow++;
        logMissingLow << " (" << asic << ", " << ch << ")";
      } else {
        const double adcMargin = mConfig.mADCMax - c.adcConst - c.adcSlope * c.adcHigherFitRange;
        const bool badADCSlope = c.adcSlope < mConfig.mADCSlopeMin || c.adcSlope > mConfig.mADCSlopeMax;
        const bool badADCMargin = adcMargin <= 0;
        const bool badTOTSlope = c.totSlope < mConfig.mTOTSlopeMin || c.totSlope > mConfig.mTOTSlopeMax;
        const bool badTOTFitRange = c.totLowerFitRange < mConfig.mTOTLowFitMin; // ToT never turned on

        if (badADCSlope || badADCMargin) {
          c.badFitMask |= BadADCFit;
          nBadADC++;
          logBadADC << " (" << asic << ", " << ch << ")";
        }
        if (badTOTSlope || badTOTFitRange) {
          c.badFitMask |= BadTOTLowFit;
          nBadTOTLow++;
          logBadTOTLow << " (" << asic << ", " << ch << ")";
        }
      }

      if (!c.seenHigh) {
        c.badFitMask |= BadTOTHighFit;
        nMissingHigh++;
        logMissingHigh << " (" << asic << ", " << ch << ")";
      } else {
        const bool badTOTSlopeHigh = c.totSlopeHigh < mConfig.mTOTSlopeHighRangeMin || c.totSlopeHigh > mConfig.mTOTSlopeHighRangeMax;
        // in test-beam 2023, default parameters = bad-channel, so we flag it:
        const bool hasDefaultSlope = c.totSlopeHigh == mConfig.mTOTHighRangeDefaultSlope;
        const bool hasDefaultConst = c.totConstHigh == mConfig.mTOTHighRangeDefaultConst;
        const bool hasDefaultParameters = hasDefaultSlope && hasDefaultConst;

        if (badTOTSlopeHigh || hasDefaultParameters) {
          c.badFitMask |= BadTOTHighFit;
          nBadTOTHigh++;
          logBadTOTHigh << " (" << asic << ", " << ch << ")";
        }
      }
    }
  }

  if (nMissingLow > 0) {
    LOG(warning) << "focal::HgcrocResponse: " << nMissingLow << " channels with no low charge injection calibration, "
                 << "replaced by the ASIC-half mean where available";
    LOG(debug) << "focal::HgcrocResponse: channels with no low charge injection calibration (asic, ch):" << logMissingLow.str();
  }
  if (nMissingHigh > 0) {
    LOG(warning) << "focal::HgcrocResponse: " << nMissingHigh << " channels with no high charge injection calibration, "
                 << "replaced by the ASIC-half mean where available";
    LOG(debug) << "focal::HgcrocResponse: channels with no high charge injection calibration (asic, ch):" << logMissingHigh.str();
  }
  if (nBadADC > 0) {
    LOG(warning) << "focal::HgcrocResponse: " << nBadADC << " channels with a bad ADC fit, "
                 << "replaced by the ASIC-half mean where available";
    LOG(debug) << "focal::HgcrocResponse: channels with a bad ADC fit (asic, ch):" << logBadADC.str();
  }
  if (nBadTOTLow > 0) {
    LOG(warning) << "focal::HgcrocResponse: " << nBadTOTLow << " channels with a bad low charge injection ToT fit, "
                 << "replaced by the ASIC-half mean where available";
    LOG(debug) << "focal::HgcrocResponse: channels with a bad low charge injection ToT fit (asic, ch):" << logBadTOTLow.str();
  }
  if (nBadTOTHigh > 0) {
    LOG(warning) << "focal::HgcrocResponse: " << nBadTOTHigh << " channels with a bad high charge injection ToT fit, "
                 << "replaced by the ASIC-half mean where available";
    LOG(debug) << "focal::HgcrocResponse: channels with a bad high charge injection ToT fit (asic, ch):" << logBadTOTHigh.str();
  }
}

void HgcrocResponse::flagDeadTOTHalves()
{
  const int nChannelsHalf = mConfig.mNChannels / 2;
  const uint8_t badTOTBit = BadTOTLowFit | BadTOTHighFit;

  for (int asic = 0; asic < mConfig.mNAsics; ++asic) {
    for (int half = 0; half < 2; ++half) {
      const int firstChannel = half * nChannelsHalf;
      const int lastChannel = firstChannel + nChannelsHalf;

      int nBadTOT = 0;
      for (int ch = firstChannel; ch < lastChannel; ++ch) {
        if (mCalibParams[asic][ch].badFitMask & badTOTBit) {
          nBadTOT++;
        }
      }

      if (nBadTOT < mConfig.mTOTBadHalfFraction * nChannelsHalf) {
        continue; // not a bad half
      }

      // for dead ToT half, flag all channels for a bad ToT fit
      for (int ch = firstChannel; ch < lastChannel; ++ch) {
        mCalibParams[asic][ch].badFitMask |= badTOTBit;
      }

      LOG(warning) << "focal::HgcrocResponse: ASIC " << asic << " half " << half << " has " << nBadTOT << "/" << nChannelsHalf << " channels with a bad ToT fit "
                   << "(dead ToT), all its ToT fits are replaced by the mean of the other half where available";
    }
  }
}

// replace the flagged groups of bad fit parameters by the mean of the good channels:
// same ASIC half -> other half of the same ASIC -> whole detector
void HgcrocResponse::regularizeBadCalibParams()
{
  using Param = double ChannelCalib::*;

  const std::vector<Param> adcParams{&ChannelCalib::adcLowerFitRange, &ChannelCalib::adcHigherFitRange, &ChannelCalib::adcConst, &ChannelCalib::adcSlope};
  const std::vector<Param> totLowParams{&ChannelCalib::totLowerFitRange, &ChannelCalib::totHigherFitRange, &ChannelCalib::totConst, &ChannelCalib::totSlope};
  const std::vector<Param> totHighParams{&ChannelCalib::totConstHigh, &ChannelCalib::totSlopeHigh};

  const int nChannelsHalf = mConfig.mNChannels / 2;

  // fills 'mean' vector with mean of fit parameters over the good channels in [firstAsic, lastAsic) x [firstChannel, lastChannel); returns nGood
  auto meanOverGood = [this](uint8_t bit, const std::vector<Param>& fitParams, int firstAsic, int lastAsic,
                             int firstChannel, int lastChannel, std::vector<double>& mean) {
    mean.assign(fitParams.size(), 0.);
    int nGood = 0;

    for (int asic = firstAsic; asic < lastAsic; ++asic) {
      for (int ch = firstChannel; ch < lastChannel; ++ch) {
        const auto& c = mCalibParams[asic][ch];

        if (c.badFitMask & bit) {
          continue;
        }
        for (size_t i = 0; i < fitParams.size(); ++i) {
          mean[i] += c.*fitParams[i];
        }

        nGood++;
      }
    }

    if (nGood > 0) {
      for (double& m : mean) {
        m /= nGood;
      }
    }

    return nGood;
  };

  auto regularizeGroup = [&](int asic, int half, uint8_t bit, const std::vector<Param>& fitParams, const std::string& fitGroup) {
    const int firstChannel = half * nChannelsHalf;
    const int lastChannel = firstChannel + nChannelsHalf;

    std::vector<int> badFitChannels;

    for (int ch = firstChannel; ch < lastChannel; ++ch) {
      if (mCalibParams[asic][ch].badFitMask & bit) {
        badFitChannels.push_back(ch);
      }
    }

    if (badFitChannels.empty()) {
      return; // nothing to replace
    }

    std::vector<double> meanParams;

    const int otherHalf = 1 - half;
    // mean of the same half
    int nGood = meanOverGood(bit, fitParams, asic, asic + 1, firstChannel, lastChannel, meanParams);
    if (nGood == 0) {
      // no good channels in half, so take the mean of the other half
      nGood = meanOverGood(bit, fitParams, asic, asic + 1, otherHalf * nChannelsHalf, (otherHalf + 1) * nChannelsHalf, meanParams);
      if (nGood > 0) {
        LOG(warning) << "focal::HgcrocResponse: ASIC " << asic << " half " << half << " has no good channels for the " << fitGroup
                     << ", so its bad fits are replaced by the mean of the other half (half " << otherHalf << ") of the ASIC";
      }
    }
    if (nGood == 0) {
      // no good channels in the other half, so take the mean of the whole detector
      nGood = meanOverGood(bit, fitParams, 0, mConfig.mNAsics, 0, mConfig.mNChannels, meanParams);
      if (nGood > 0) {
        LOG(warning) << "focal::HgcrocResponse: ASIC " << asic << " has no good channels for the " << fitGroup
                     << ", so the bad fits of half " << half << " are replaced by the mean of the whole detector instead of the ASIC-half mean";
      }
    }
    if (nGood == 0) {
      // no good channels in the detector
      LOG(fatal) << "focal::HgcrocResponse: no good channels in the whole detector for the " << fitGroup;
    }

    // replacing bad parameters for the mean values
    for (int ch : badFitChannels) {
      auto& c = mCalibParams[asic][ch];
      for (size_t i = 0; i < fitParams.size(); ++i) {
        c.*fitParams[i] = meanParams[i];
      }
      if (bit == BadADCFit) { // the mean does not guarantee adcMargin > 0, so check it again after the substitution
        const double adcMargin = mConfig.mADCMax - c.adcConst - c.adcSlope * c.adcHigherFitRange;
        if (adcMargin <= 0) {
          LOG(fatal) << "focal::HgcrocResponse: the ADC fit parameters of ASIC " << asic << " half " << half
                     << " leave no ADC counts above the linear range (adcMargin = "
                     << adcMargin << " <= 0) after substitution of invalid fit parameters by the mean";
        }
      }
    }
  };

  for (int asic = 0; asic < mConfig.mNAsics; ++asic) {
    for (int half = 0; half < 2; ++half) {
      regularizeGroup(asic, half, BadADCFit, adcParams, "ADC fit");
      regularizeGroup(asic, half, BadTOTLowFit, totLowParams, "ToT low charge injection fit");
      regularizeGroup(asic, half, BadTOTHighFit, totHighParams, "ToT high charge injection fit");
    }
  }
}

void HgcrocResponse::computeDerivedParams()
{
  for (auto& row : mCalibParams) {
    for (auto& c : row) {
      c.gain = c.adcSlope;
      c.qLin = c.adcHigherFitRange;
      c.adcMargin = mConfig.mADCMax - c.adcConst - c.gain * c.qLin;
      c.qSat = c.qLin + 2 * c.adcMargin / c.gain;
      c.qTOT = c.totLowerFitRange;
    }
  }
}

// PADS: fills mChannelLookup; returns the number of Common Mode Noise groups
int HgcrocResponse::buildPadChannelLookup(const Geometry& geometry)
{
  PadMapper padMapper;
  const int nChannelsPerHalf = PadMapper::NCHANNELS / 2;

  if (mConfig.mNChannels != static_cast<int>(PadMapper::NCHANNELS)) {
    LOG(fatal) << "focal::HgcrocResponse: number of channels per ASIC from PadMapper does not match PadSimParam.mNChannels";
  }

  const PadIndex padIndex = geometry.getPadIndex();

  // Importing FoCal-E geometry:
  const int nLayers = padIndex.getNLayers();       // all FoCal-E layers, pixel layers included
  const int nPadsX = padIndex.getNPadsXInSensor(); // pads per sensor along x (9)
  const int nPadsY = padIndex.getNPadsYInSensor(); // pads per sensor along y (8)
  if (padIndex.getNChannels() == 0 || nPadsX == 0 || nPadsY == 0) {
    LOG(fatal) << "focal::HgcrocResponse: PadIndex from the geometry is not configured";
  }
  // sensors tile the global (row, col) grid of a layer in blocks of nPadsY x nPadsX pads (see PadIndex)
  const int nSensorsXInLayer = padIndex.getNCols() / nPadsX;
  const int nSensorsYInLayer = padIndex.getNRows() / nPadsY;

  // calculating the number of pad layers in the detector
  int nPadLayers = 0;
  for (int layer = 0; layer < nLayers; ++layer) {
    if (!geometry.isPixelLayer(layer)) {
      ++nPadLayers;
    }
  }

  if (nPadLayers > mConfig.mNAsics) {
    LOG(fatal) << "focal::HgcrocResponse: " << nPadLayers << " pad layers in the geometry, but only "
               << mConfig.mNAsics << " test-beam calibrated ASICs";
  }

  // filling mChannelLookup
  mChannelLookup.assign(padIndex.getNChannels(), ChannelAddress{});
  for (int index = 0; index < padIndex.getNChannels(); ++index) {
    // position inside the sensor
    const auto loc = padIndex.getPadLocation(index);

    if (geometry.isPixelLayer(loc.layer)) {
      continue;
    }
    // corresponding test-beam ASIC
    int tbASIC = loc.layer;
    for (int l = 0; l < loc.layer; ++l) {
      if (geometry.isPixelLayer(l)) {
        --tbASIC;
      }
    }

    // position on the global grid of the layer
    const auto [layer, row, col] = padIndex.getLayerRowColFromIndex(index);

    // channel in test-beam ASIC; PadMapper's "col" (8) is our pad row from the top, its "row" (9) is our padX
    const int channel = padMapper.getChannelID(nPadsY - 1 - loc.padY, loc.padX);

    // calculating unique index to mCommonModeNoise array
    const int half = (channel < nChannelsPerHalf) ? 0 : 1;
    const int sensorRow = row / nPadsY;
    const int sensorCol = col / nPadsX;
    const int padLayer = tbASIC;
    const int sensorIndex = padLayer * (nSensorsYInLayer * nSensorsXInLayer) + sensorRow * nSensorsXInLayer + sensorCol;
    const int cmnIndex = 2 * sensorIndex + half;

    mChannelLookup[index].tbASIC = tbASIC;
    mChannelLookup[index].channel = channel;
    mChannelLookup[index].cmnIndex = cmnIndex;
  }

  const int nSensorsPerLayer = nSensorsXInLayer * nSensorsYInLayer;
  const int nPadSensors = nPadLayers * nSensorsPerLayer;

  return 2 * nPadSensors; // number of ASIC halves (CMN groups)
}

int HgcrocResponse::buildHCALChannelLookup(const Geometry& geometry)
{
  HCALIndex hcalIndex = geometry.getHCALIndex();
  if (hcalIndex.getNChannels() == 0) {
    LOG(fatal) << "focal::HgcrocResponse: HCALIndex from the geometry is not configured";
  }

  mChannelLookup.assign(hcalIndex.getNChannels(), ChannelAddress{});

  // Default for now, before real/full mapping file is available
  // Using pad test-beam calibrations, until there are HCAL DAC scans per chip
  if (!mConfig.mUseTestBeamMapping) {
    const int nChannelsPerHalf = mConfig.mNChannels / 2;
    const int nChips = (hcalIndex.getNChannels() + mConfig.mNChannels - 1) / mConfig.mNChannels;
    for (int index = 0; index < hcalIndex.getNChannels(); ++index) {
      const int chip = index / mConfig.mNChannels;
      const int channel = index % mConfig.mNChannels;
      mChannelLookup[index].tbASIC = chip % mConfig.mNAsics;
      mChannelLookup[index].channel = channel;
      mChannelLookup[index].cmnIndex = 2 * chip + channel / nChannelsPerHalf;
    }
    LOG(info) << "focal::HgcrocResponse: " << hcalIndex.getNChannels() << " HCAL towers mapped on " << nChips << " chips (placeholder mapping)";
    return 2 * nChips;
  }

  // Test-beam mapping
  TString mappingFile = mConfig.mMappingFile;
  gSystem->ExpandPathName(mappingFile);
  HCALMapper mapper(mappingFile.Data());

  // Loop over all electronics addresses and fill mChannelLookup using the mapping file
  int nMappedTowers = 0;
  for (int cru = 0; cru < constants::HCAL_NCRUS; cru++) {
    for (int gbt = 0; gbt < constants::HCAL_NGBTLINKS_PER_CRU; gbt++) {
      for (int roc = 0; roc < constants::HCAL_NREADOUTCHIPS; roc++) {
        for (int link = 0; link < constants::HCAL_NDATALINKS; link++) {
          for (int chn = 0; chn < constants::HCAL_NCHANNELS; chn++) {

            auto [fileRow, fileCol] = mapper.getRowCol(cru, gbt, roc, link, chn);
            if (fileRow < 0)
              continue;

            int index = hcalIndex.getIndexFromRowCol(fileRow, fileCol);

            if (index < 0) {
              LOG(warning) << "focal::HgcrocResponse: HCAL channel mapping has invalid index for row " << fileRow << ", col " << fileCol;
              continue;
            }

            if (mChannelLookup[index].tbASIC >= 0) {
              LOG(warning) << "focal::HgcrocResponse: HCAL channel mapping has duplicate entry for index " << index;
              continue;
            }

            int chip = (cru * constants::HCAL_NGBTLINKS_PER_CRU + gbt) * constants::HCAL_NREADOUTCHIPS + roc;
            int tbASIC = chip % mConfig.mNAsics; // Using pad test-beam calibrations, until there are HCAL DAC scans per chip
            int channel = link * constants::HCAL_NCHANNELS + chn;
            int cmnIndex = 2 * chip + link;

            mChannelLookup[index].tbASIC = tbASIC;
            mChannelLookup[index].channel = channel;
            mChannelLookup[index].cmnIndex = cmnIndex;
            ++nMappedTowers;
          }
        }
      }
    }
  }

  // HCALMapper only logs an error for a missing or unreadable file, which would leave every tower unmapped
  if (nMappedTowers == 0) {
    LOG(fatal) << "focal::HgcrocResponse: no HCAL towers mapped from " << mappingFile.Data();
  }
  LOG(info) << "focal::HgcrocResponse: " << nMappedTowers << " of " << hcalIndex.getNChannels() << " HCAL towers mapped (mapping file " << mappingFile.Data() << "), unmapped towers are not read out";

  return 2 * constants::HCAL_NCRUS * constants::HCAL_NGBTLINKS_PER_CRU * constants::HCAL_NREADOUTCHIPS; // return 2 * max number of chips (overkill for the testbeam mapping, but should continue to work for the full detector)
}

// for each collision, draw CMN for all ASIC-halves
void HgcrocResponse::startCollision()
{
  if (!mInitialized) {
    LOG(fatal) << "focal::HgcrocResponse: init() must be called before startCollision()";
  }

  TRandom* randomGenerator = getRandomGenerator();

  for (double& cmn : mCommonModeNoise) {
    cmn = randomGenerator->Gaus(0., mConfig.mCMNADC);
  }

  // set here and only reset by init(), not between collisions: simulateResponse() only checks that
  // startCollision() was called at least once since init(); calling it once per collision is up to the caller
  mIsCollisionStarted = true;
}

HgcrocResponse::ChannelData HgcrocResponse::simulateResponse(int index, double charge)
{
  if (!mIsCollisionStarted) {
    LOG(fatal) << "focal::HgcrocResponse: startCollision() must be called before simulateResponse()";
  }
  if (index < 0 || index >= static_cast<int>(mChannelLookup.size())) {
    LOG(fatal) << "focal::HgcrocResponse: out-of-range call for index " << index;
  }
  if (mChannelLookup[index].tbASIC < 0) {
    LOG(fatal) << "focal::HgcrocResponse: index " << index << " is not mapped to a test-beam calibration channel (pixel layer?)";
  }

  const auto& chAddress = mChannelLookup[index];
  const int tbASIC = chAddress.tbASIC;
  const int channel = chAddress.channel;
  const int cmnIndex = chAddress.cmnIndex;
  const double adcGain = mCalibParams[tbASIC][channel].gain;
  const double cmn = mCommonModeNoise[cmnIndex];

  TRandom* randomGenerator = getRandomGenerator();

  const double noisyCharge = charge + randomGenerator->Gaus(0, mConfig.mNoiseADC / adcGain);

  const int adc = simulateADC(tbASIC, channel, noisyCharge, cmn);
  const int tot = simulateTOT(tbASIC, channel, noisyCharge);
  const int toa = simulateTOA(noisyCharge);
  uint8_t flag = 0;

  if (tot > 0) {
    flag |= Digit::kTOTPresent;
  }
  if (adc >= mConfig.mADCMax && tot == 0) {
    flag |= Digit::kADCSaturated;
  }

  return HgcrocResponse::ChannelData{adc, tot, toa, flag, noisyCharge};
}

int HgcrocResponse::simulateADC(int tbASIC, int channel, double charge, double cmn)
{
  const auto& calib = mCalibParams[tbASIC][channel];
  const double gain = calib.gain;
  const double adcConst = calib.adcConst;
  const double qLin = calib.qLin;
  const double qSat = calib.qSat;

  double adcSignal = 0;

  if (charge <= qLin) {
    adcSignal = gain * charge;
  } else if (charge < qSat) {
    const double x = charge - qLin;
    adcSignal = gain * qLin + gain * x - gain * x * x / (2 * (qSat - qLin));
  } else {
    return mConfig.mADCMax;
  }

  const double adc = adcSignal + adcConst + cmn;
  return std::clamp(static_cast<int>(std::round(adc)), 0, mConfig.mADCMax);
}

int HgcrocResponse::simulateTOT(int tbASIC, int channel, double charge)
{
  const auto& calib = mCalibParams[tbASIC][channel];
  const double qTOT = calib.qTOT;

  if (charge < qTOT) {
    return 0;
  }

  const double totConst = calib.totConst;
  const double totSlope = calib.totSlope;
  const double totConstHigh = calib.totConstHigh;
  const double totSlopeHigh = calib.totSlopeHigh;
  const double transitionLow = mConfig.mTOTTransitionLow;
  const double transitionHigh = mConfig.mTOTTransitionHigh;

  auto totLow = [&](double q) {
    return totConst + totSlope * q;
  };
  auto totHigh = [&](double q) {
    return totConstHigh + totSlopeHigh * q;
  };

  double totSignal = 0;

  if (charge < transitionLow) {
    totSignal = totLow(charge);
  } else if (charge < transitionHigh) {
    // no calibration data between transitionLow and transitionHigh (by default 0.5 and 2.0 pC): neither
    // charge-injection scan covers this range, so we assume a straight line joining the low- and high-range fits
    totSignal = totLow(transitionLow) + (totHigh(transitionHigh) - totLow(transitionLow)) * (charge - transitionLow) / (transitionHigh - transitionLow);
  } else {
    totSignal = totHigh(charge);
  }

  TRandom* randomGenerator = getRandomGenerator();

  const double tot = totSignal + randomGenerator->Gaus(0, mConfig.mTOTSmear);
  return std::clamp(static_cast<int>(std::round(tot)), 1, mConfig.mTOTMax);
}

int HgcrocResponse::simulateTOA(double charge)
{
  if (charge > mConfig.mTOAThreshold) {
    return 1;
  }
  return 0;
}

double HgcrocResponse::getCharge(int index, int adc, int tot) const
{
  if (index < 0 || index >= static_cast<int>(mChannelLookup.size())) {
    LOG(fatal) << "focal::HgcrocResponse: out-of-range call for index " << index;
  }
  if (mChannelLookup[index].tbASIC < 0) {
    LOG(fatal) << "focal::HgcrocResponse: index " << index << " is not mapped to a test-beam calibration channel (pixel layer?)";
  }

  const auto& chAddress = mChannelLookup[index];
  const int tbASIC = chAddress.tbASIC;
  const int channel = chAddress.channel;

  const auto& calib = mCalibParams[tbASIC][channel];
  const double gain = calib.gain;
  const double adcConst = calib.adcConst;
  const double qLin = calib.qLin;
  const double qSat = calib.qSat;
  const double totConst = calib.totConst;
  const double totSlope = calib.totSlope;
  const double totConstHigh = calib.totConstHigh;
  const double totSlopeHigh = calib.totSlopeHigh;
  const double adcMargin = calib.adcMargin;

  const double transitionLow = mConfig.mTOTTransitionLow;
  const double transitionHigh = mConfig.mTOTTransitionHigh;

  auto totLow = [&](double q) {
    return totConst + totSlope * q;
  };
  auto totHigh = [&](double q) {
    return totConstHigh + totSlopeHigh * q;
  };

  double q = 0;

  if (tot == 0) {
    const double y = adc - adcConst;
    if (y <= gain * qLin) {
      q = y / gain;
    } else if (adc < mConfig.mADCMax) {
      q = qLin + (qSat - qLin) * (1 - std::sqrt(std::max(0., 1. - (y - gain * qLin) / adcMargin)));
    } else {
      q = qSat;
    }
  } else {
    if (tot < totLow(transitionLow)) {
      q = (tot - totConst) / totSlope;
    } else if (tot < totHigh(transitionHigh)) {
      q = transitionLow + (tot - totLow(transitionLow)) * (transitionHigh - transitionLow) / (totHigh(transitionHigh) - totLow(transitionLow));
    } else {
      q = (tot - totConstHigh) / totSlopeHigh;
    }
  }

  return q;
}

} // namespace focal
} // namespace o2
