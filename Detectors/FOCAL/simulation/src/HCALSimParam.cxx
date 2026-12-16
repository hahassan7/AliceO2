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

#include "FOCALSimulation/HCALSimParam.h"
#include <iostream>

O2ParamImpl(o2::focal::HCALSimParam);

using namespace o2::focal;

std::ostream& o2::focal::operator<<(std::ostream& stream, const o2::focal::HCALSimParam& s)
{
  s.PrintStream(stream);
  return stream;
}

void HCALSimParam::PrintStream(std::ostream& stream) const
{
  stream << "FOCALHSimParam.mApplyBirks = " << ((mApplyBirks) ? "true" : "false");
  stream << "\nFOCALHSimParam.mBirksConstant = " << mBirksConstant;
  stream << "\nFOCALHSimParam.mAttenuationLength = " << mAttenuationLength;
  stream << "\nFOCALHSimParam.mFibreLightSpeed = " << mFibreLightSpeed;
  stream << "\nFOCALHSimParam.mPhotoelectronsPerMeV = " << mPhotoelectronsPerMeV;
  stream << "\nFOCALHSimParam.mSiPMPixels = " << mSiPMPixels;
  stream << "\nFOCALHSimParam.mSiPMGain = " << mSiPMGain;
  stream << "\nFOCALHSimParam.mSiPMCrosstalk = " << mSiPMCrosstalk;
  stream << "\nFOCALHSimParam.mDarkCountRate = " << mDarkCountRate;
  stream << "\nFOCALHSimParam.mIntegrationWindow = " << mIntegrationWindow;
  stream << "\nFOCALHSimParam.mBoardCrosstalk = " << mBoardCrosstalk;
  stream << "\nFOCALHSimParam.mDistToSiPM = " << mDistToSiPM;
  stream << "\nFOCALHSimParam.mPulseRiseTime = " << mPulseRiseTime;
  stream << "\nFOCALHSimParam.mPulseFallTime = " << mPulseFallTime;
  stream << "\nFOCALHSimParam.mConveyorGain = " << mConveyorGain;
  stream << "\nFOCALHSimParam.mTOTTransitionLow = " << mTOTTransitionLow;
  stream << "\nFOCALHSimParam.mTOTTransitionHigh = " << mTOTTransitionHigh;
  stream << "\nFOCALHSimParam.mTOTSmear = " << mTOTSmear;
  stream << "\nFOCALHSimParam.mNoiseADC = " << mNoiseADC;
  stream << "\nFOCALHSimParam.mCMNADC = " << mCMNADC;
  stream << "\nFOCALHSimParam.mTOAThreshold = " << mTOAThreshold;
  stream << "\nFOCALHSimParam.mReadoutAllChannels = " << ((mReadoutAllChannels) ? "true" : "false");
  stream << "\nFOCALHSimParam.mUseBadChannels = " << ((mUseBadChannels) ? "true" : "false");
  stream << "\nFOCALHSimParam.mCalibFileLowRange = " << mCalibFileLowRange;
  stream << "\nFOCALHSimParam.mCalibFileHighRange = " << mCalibFileHighRange;
  stream << "\nFOCALHSimParam.mNAsics = " << mNAsics;
  stream << "\nFOCALHSimParam.mNChannels = " << mNChannels;
  stream << "\nFOCALHSimParam.mADCMax = " << mADCMax;
  stream << "\nFOCALHSimParam.mTOTMax = " << mTOTMax;
  stream << "\nFOCALHSimParam.mADCSlopeMin = " << mADCSlopeMin;
  stream << "\nFOCALHSimParam.mADCSlopeMax = " << mADCSlopeMax;
  stream << "\nFOCALHSimParam.mTOTSlopeMin = " << mTOTSlopeMin;
  stream << "\nFOCALHSimParam.mTOTSlopeMax = " << mTOTSlopeMax;
  stream << "\nFOCALHSimParam.mTOTSlopeHighRangeMin = " << mTOTSlopeHighRangeMin;
  stream << "\nFOCALHSimParam.mTOTSlopeHighRangeMax = " << mTOTSlopeHighRangeMax;
  stream << "\nFOCALHSimParam.mTOTLowFitMin = " << mTOTLowFitMin;
  stream << "\nFOCALHSimParam.mTOTHighRangeDefaultSlope = " << mTOTHighRangeDefaultSlope;
  stream << "\nFOCALHSimParam.mTOTHighRangeDefaultConst = " << mTOTHighRangeDefaultConst;
  stream << "\nFOCALHSimParam.mTOTBadHalfFraction = " << mTOTBadHalfFraction;
  stream << "\nFOCALHSimParam.mMappingFile = " << mMappingFile;
  stream << "\nFOCALHSimParam.mUseTestBeamMapping = " << ((mUseTestBeamMapping) ? "true" : "false");
  stream << "\nFOCALHSimParam.mDebugStream = " << ((mDebugStream) ? "true" : "false");
}
