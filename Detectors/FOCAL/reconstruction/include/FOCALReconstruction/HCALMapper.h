#ifndef ALICEO2_FOCAL_HCALMAPPER_H
#define ALICEO2_FOCAL_HCALMAPPER_H

#include <array>
#include <cstdint>
#include <string>

#include "DataFormatsFOCAL/Readout.h"

namespace o2::focal
{

class HCALMapper
{
 public:
  HCALMapper(const std::string mapping);

  void init(const std::string mapping);

  int8_t getRow(int cru, int gbt, int roc, int link, int chn) const;
  int8_t getCol(int cru, int gbt, int roc, int link, int chn) const;

  std::pair<int8_t, int8_t> getRowCol(int cru, int gbt, int roc, int link, int chn) const;

 private:
  // maybe represent a channel address with one number instead of indexing every connection?
  using ChannelCoordinates = std::pair<int8_t, int8_t>;
  using DataLinkChannels = std::array<ChannelCoordinates, readout::DataLink::NUM_CHANNELS>;
  using ROCDataLinks = std::array<DataLinkChannels, readout::ReadoutChip::NUM_DATALINKS>;
  using GBTLinkROCs = std::array<ROCDataLinks, readout::GBTLink::NUM_READOUTCHIPS>;
  using CRULinkGBTs = std::array<GBTLinkROCs, 24>; // TODO: 24 links per CRU card, define this somewhere?
  using DetectorCRUs = std::array<CRULinkGBTs, 2>; // TODO: un-hardcode # of CRUs

  static DetectorCRUs makeDefaultMapping()
  {
    DetectorCRUs mapping{};
    for (auto& cru : mapping) {
      for (auto& gbt : cru) {
        for (auto& roc : gbt) {
          for (auto& lnk : roc) {
            lnk.fill(ChannelCoordinates{-1, -1});
          }
        }
      }
    }

    return mapping;
  }

  DetectorCRUs mMapping = makeDefaultMapping(); // will be a five-dimensional array of 2-tuples
};

} // namespace o2::focal

#endif
