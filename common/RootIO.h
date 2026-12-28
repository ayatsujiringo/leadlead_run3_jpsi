#pragma once

#include <TDirectory.h>
#include <TString.h>
#include <stdexcept>
#include <string>

namespace rootio
{
// Objects read from a ROOT directory remain owned by their file.
template <class T> T &Get(TDirectory &dir, const TString &path)
{
  auto *object = dir.Get<T>(path);
  if (!object)
    throw std::runtime_error(std::string("Missing ") + dir.GetPath() + "/" + path.Data());
  return *object;
}

inline TDirectory &Directory(TDirectory &parent, const TString &path)
{
  auto *dir = parent.mkdir(path, "", kTRUE);
  if (!dir)
    throw std::runtime_error("Cannot create directory " + std::string(path.Data()));
  return *dir;
}

inline void Save(TDirectory &dir, const TObject &object)
{
  if (dir.WriteTObject(&object, object.GetName(), "Overwrite") <= 0)
    throw std::runtime_error(std::string("Cannot write ") + dir.GetPath() + "/" + object.GetName());
}
} // namespace rootio
