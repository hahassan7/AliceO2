#ifndef ALICEO2_FOCAL_HCALMAPPER_H
#define ALICEO2_FOCAL_HCALMAPPER_H

#include <array>
#include <cstdint>
#include <string>

#include "DataFormatsFOCAL/Constants.h"

namespace o2::focal
{

class HCALMapper
{
 public:
  HCALMapper(const std::string& mapping);

  void init(const std::string& mapping);

  int8_t getRow(int cru, int gbt, int roc, int link, int chn) const;
  int8_t getCol(int cru, int gbt, int roc, int link, int chn) const;

  std::pair<int8_t, int8_t> getRowCol(int cru, int gbt, int roc, int link, int chn) const;

 private:
  // maybe represent a channel address with one number instead of indexing every connection?
  using ChannelCoordinates = std::pair<int8_t, int8_t>;
  using DataLinkChannels = std::array<ChannelCoordinates, constants::HCAL_NCHANNELS>;
  using ROCDataLinks = std::array<DataLinkChannels, constants::HCAL_NDATALINKS>;
  using GBTLinkROCs = std::array<ROCDataLinks, constants::HCAL_NREADOUTCHIPS>;
  using CRULinkGBTs = std::array<GBTLinkROCs, constants::HCAL_NGBTLINKS_PER_CRU>; // 24 links per CRU card
  using DetectorCRUs = std::array<CRULinkGBTs, constants::HCAL_NCRUS>;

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
