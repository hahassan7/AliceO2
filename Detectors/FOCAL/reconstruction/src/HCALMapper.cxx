#include <filesystem>
#include <istream>

#include "Framework/Logger.h"

#include "FOCALReconstruction/HCALMapper.h"

using namespace o2::focal;

HCALMapper::HCALMapper(const std::string& mapping)
{
  init(mapping);
}

void HCALMapper::init(const std::string& mapping)
{
  if (not std::filesystem::exists(mapping)) {
    LOGF(error, "File '%s' does not exist or can't be opened", mapping);
    return;
  }

  std::ifstream infile(mapping);
  std::string line;
  int lineNumber = 0;
  int numMappedChannels = 0;
  int numBadLines = 0;
  while (std::getline(infile, line)) {
    ++lineNumber;
    if (line.empty() || line.starts_with("//")) {
      continue;
    }

    std::istringstream iss(line);
    int row, col, cru, gbt, roc, lnk, chn;
    if (!(iss >> row >> col >> cru >> gbt >> roc >> lnk >> chn)) {
      ++numBadLines;
      LOGF(warn, "Malformed line in mapping file (line: %d)", lineNumber);
      continue;
    }

    mMapping.at(cru).at(gbt).at(roc).at(lnk).at(chn).first = row;
    mMapping.at(cru).at(gbt).at(roc).at(lnk).at(chn).second = col;
    ++numMappedChannels;
  }

  constexpr size_t numChannels = constants::HCAL_NGBTLINKS_PER_CRU * constants::HCAL_NCRUS * // 24 LpGBT links per CRU (HCal will have 2)
                                 constants::HCAL_NREADOUTCHIPS *
                                 constants::HCAL_NDATALINKS *
                                 constants::HCAL_NCHANNELS;

  LOGF(info, "Finished loading mapping file. %d out of %d channels were mapped (%d malformed entries skipped)", numMappedChannels, numChannels, numBadLines);
}

int8_t HCALMapper::getRow(int cru, int gbt, int roc, int link, int chn) const
{
  return mMapping.at(cru)
    .at(gbt)
    .at(roc)
    .at(link)
    .at(chn)
    .first;
}

int8_t HCALMapper::getCol(int cru, int gbt, int roc, int link, int chn) const
{
  return mMapping.at(cru)
    .at(gbt)
    .at(roc)
    .at(link)
    .at(chn)
    .second;
}

std::pair<int8_t, int8_t> HCALMapper::getRowCol(int cru, int gbt, int roc, int link, int chn) const
{
  return mMapping.at(cru)
    .at(gbt)
    .at(roc)
    .at(link)
    .at(chn);
}
