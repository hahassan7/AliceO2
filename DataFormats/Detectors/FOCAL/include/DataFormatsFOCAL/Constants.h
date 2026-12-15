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
#ifndef ALICEO2_FOCAL_CONSTANTS_H
#define ALICEO2_FOCAL_CONSTANTS_H

namespace o2::focal::constants
{
// Pad constants
constexpr int PADLAYER_MODULE_NCHANNELS = 72;
constexpr int PADLAYER_MODULE_NHALVES = 2;
constexpr int PADS_NLAYERS = 20;
constexpr int PIXELS_NLAYERS = 2;
constexpr int PADLAYER_WINDOW_LENGTH = 20;
constexpr double FOCAL_TIMESAMPLE = 100.; //this is here, becase it is used in Digit.h, but not defined in Constants.h

// HCAL constants
constexpr int HCAL_NCRUS = 2;
constexpr int HCAL_NGBTLINKS_PER_CRU = 24;
constexpr int HCAL_NREADOUTCHIPS = 3;
constexpr int HCAL_NDATALINKS = 2;
constexpr int HCAL_NCHANNELS = 36;

} // namespace o2::focal::constants

#endif // ALICEO2_FOCAL_CONSTANTS_H