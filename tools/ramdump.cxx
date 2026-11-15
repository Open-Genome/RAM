// ramdump: write a RAM file back out as SAM, the way `samtools view` does.
// `ramdump -h file.ram` should reproduce the SAM the file was built from, and
// `ramdump -c region` should agree with `samtools view -c region`.

#include "ramcore/RecordBlocks.h"
#include "ramcore/RAMNTupleView.h"
#include "rntuple/RAMFile.h"
#include "rntuple/RAMNTupleRecord.h"

#include <ROOT/RNTupleReader.hxx>
#include <ROOT/RNTupleTypes.hxx>
#include <ROOT/RNTupleView.hxx>
#include <Rtypes.h>

#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iostream>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace {

// Fields go into one buffer handed to fwrite in 1 MB blocks; formatting
// millions of records through std::ostream costs more than the query itself.
struct SamWriter {
   static constexpr size_t kFlushAt = 1U << 20;

   FILE *out;
   std::string buf{};
   int error = 0; // errno of the first write that failed

   explicit SamWriter(FILE *f) : out(f) { buf.reserve(kFlushAt + 4096); }
   ~SamWriter() { Flush(); }
   SamWriter(const SamWriter &) = delete;
   SamWriter(SamWriter &&) = delete;
   SamWriter &operator=(const SamWriter &) = delete;
   SamWriter &operator=(SamWriter &&) = delete;

   void Str(std::string_view s) { buf += s; }
   void Tab() { buf += '\t'; }
   void Int(long long v) { buf += std::to_string(v); }

   void EndLine()
   {
      buf += '\n';
      if (buf.size() >= kFlushAt)
         Flush();
   }

   void Flush()
   {
      if (buf.empty())
         return;
      if (std::fwrite(buf.data(), sizeof(char), buf.size(), out) != buf.size() && error == 0)
         error = errno;
      buf.clear();
   }

   // Writes what is left and reports whether everything reached the output; a
   // full disk or a closed pipe often shows only when stdio's buffer is flushed.
   [[nodiscard]] bool Finish()
   {
      Flush();
      if (std::fflush(out) != 0 && error == 0)
         error = errno;
      return error == 0 && std::ferror(out) == 0;
   }
};

void WriteHeader(const RAMFile &file, SamWriter &out)
{
   for (const auto &line : file.GetMetadata().header_lines) {
      out.Str(line);
      out.EndLine();
   }
}

// Reads records one field at a time, straight into a record's members. A view
// of the whole record (GetView<RAMNTupleRecord>) looks up ROOT's dictionary for
// the class, and that starts ROOT's interpreter: about 0.4 s and 150 MB before
// the first record. The members are plain types and need neither.
class RecordReader {
   RAMNTupleRecord m_record;
   ROOT::RNTupleView<uint16_t> m_flag;
   ROOT::RNTupleView<int32_t> m_refid;
   ROOT::RNTupleView<int32_t> m_pos;
   ROOT::RNTupleView<uint8_t> m_mapq;
   ROOT::RNTupleView<std::vector<uint32_t>> m_cigar;
   ROOT::RNTupleView<int32_t> m_refnext;
   ROOT::RNTupleView<int32_t> m_pnextDelta;
   ROOT::RNTupleView<int32_t> m_tlenDelta;
   ROOT::RNTupleView<std::string> m_seqLit;
   ROOT::RNTupleView<std::vector<uint32_t>> m_seqDiff;
   ROOT::RNTupleView<std::string> m_qual;
   ROOT::RNTupleView<int32_t> m_tagNm;
   ROOT::RNTupleView<int32_t> m_tagAs;
   ROOT::RNTupleView<int32_t> m_tagXs;
   ROOT::RNTupleView<int32_t> m_tagMq;
   ROOT::RNTupleView<uint32_t> m_tagRg;
   ROOT::RNTupleView<uint32_t> m_tagPg;
   ROOT::RNTupleView<std::string> m_tagMd;
   ROOT::RNTupleView<std::string> m_tagMc;
   ROOT::RNTupleView<std::string> m_tagSa;
   ROOT::RNTupleView<std::string> m_tagXa;
   ROOT::RNTupleView<uint32_t> m_tagOrder;
   ROOT::RNTupleView<std::vector<std::string>> m_tags;
   ROOT::RNTupleView<uint32_t> m_compressionFlags;

public:
   explicit RecordReader(ROOT::RNTupleReader &reader)
      : m_flag(reader.GetView("record.flag", &m_record.flag)),
        m_refid(reader.GetView("record.refid", &m_record.refid)),
        m_pos(reader.GetView("record.pos", &m_record.pos)),
        m_mapq(reader.GetView("record.mapq", &m_record.mapq)),
        m_cigar(reader.GetView("record.cigar", &m_record.cigar)),
        m_refnext(reader.GetView("record.refnext", &m_record.refnext)),
        m_pnextDelta(reader.GetView("record.pnext_delta", &m_record.pnext_delta)),
        m_tlenDelta(reader.GetView("record.tlen_delta", &m_record.tlen_delta)),
        m_seqLit(reader.GetView("record.seq_lit", &m_record.seq_lit)),
        m_seqDiff(reader.GetView("record.seq_diff", &m_record.seq_diff)),
        m_qual(reader.GetView("record.qual", &m_record.qual)),
        m_tagNm(reader.GetView("record.tag_nm", &m_record.tag_nm)),
        m_tagAs(reader.GetView("record.tag_as", &m_record.tag_as)),
        m_tagXs(reader.GetView("record.tag_xs", &m_record.tag_xs)),
        m_tagMq(reader.GetView("record.tag_mq", &m_record.tag_mq)),
        m_tagRg(reader.GetView("record.tag_rg", &m_record.tag_rg)),
        m_tagPg(reader.GetView("record.tag_pg", &m_record.tag_pg)),
        m_tagMd(reader.GetView("record.tag_md", &m_record.tag_md)),
        m_tagMc(reader.GetView("record.tag_mc", &m_record.tag_mc)),
        m_tagSa(reader.GetView("record.tag_sa", &m_record.tag_sa)),
        m_tagXa(reader.GetView("record.tag_xa", &m_record.tag_xa)),
        m_tagOrder(reader.GetView("record.tag_order", &m_record.tag_order)),
        m_tags(reader.GetView("record.tags", &m_record.tags)),
        m_compressionFlags(reader.GetView("record.compression_flags", &m_record.compression_flags))
   {
   }
   ~RecordReader() = default;
   // The views write into m_record, so the reader must stay where it was built.
   RecordReader(const RecordReader &) = delete;
   RecordReader(RecordReader &&) = delete;
   RecordReader &operator=(const RecordReader &) = delete;
   RecordReader &operator=(RecordReader &&) = delete;

   RAMNTupleRecord &operator()(ROOT::NTupleSize_t row)
   {
      m_flag(row);
      m_refid(row);
      m_pos(row);
      m_mapq(row);
      m_cigar(row);
      m_refnext(row);
      m_pnextDelta(row);
      m_tlenDelta(row);
      m_seqLit(row);
      m_seqDiff(row);
      m_qual(row);
      m_tagNm(row);
      m_tagAs(row);
      m_tagXs(row);
      m_tagMq(row);
      m_tagRg(row);
      m_tagPg(row);
      m_tagMd(row);
      m_tagMc(row);
      m_tagSa(row);
      m_tagXa(row);
      m_tagOrder(row);
      m_tags(row);
      m_compressionFlags(row);
      return m_record;
   }
};

void WriteRecord(const RAMFile &file, std::string_view name, const RAMNTupleRecord &rec, std::string_view seq,
                 const std::string &qual, SamWriter &out)
{
   out.Str(name);
   out.Tab();
   out.Int(rec.GetFLAG());
   out.Tab();
   out.Str(file.GetRname(rec.GetREFID()));
   out.Tab();
   out.Int(rec.GetPOS());
   out.Tab();
   out.Int(rec.GetMAPQ());
   out.Tab();
   out.Str(rec.GetCIGAR());
   out.Tab();
   out.Str(file.GetRnext(rec.GetREFNEXT()));
   out.Tab();
   const bool sameRef = file.MateOnSameRef(rec);
   out.Int(rec.GetPNEXT(sameRef));
   out.Tab();
   out.Int(rec.GetTLEN(sameRef));
   out.Tab();
   out.Str(seq);
   out.Tab();
   out.Str(qual);
   file.AppendTags(rec, out.buf);
   out.EndLine();
}

void Usage()
{
   std::cerr << "Usage: ramdump [options] <in.ram> [region]\n"
             << "Options:\n"
             << "  -h        include the header in the output\n"
             << "  -H        print the header only\n"
             << "  -c        print only the number of matching records\n"
             << "  -f INT    only records with all of these FLAG bits set\n"
             << "  -F INT    only records with none of these FLAG bits set\n"
             << "  -o FILE   write to FILE instead of stdout\n"
             << "\nRegion is rname[:start[-end]], 1-based and inclusive, as in samtools.\n";
}

// Accepts 0x900 as well as 2304, as samtools does.
bool ParseFlag(const std::string &text, uint16_t &out)
{
   constexpr int kAnyBase = 0;
   char *end = nullptr;
   errno = 0;
   const long value = std::strtol(text.c_str(), &end, kAnyBase);
   if (text.empty() || *end != '\0' || errno == ERANGE || value < 0 || value > UINT16_MAX)
      return false;
   out = static_cast<uint16_t>(value);
   return true;
}

} // namespace

// A damaged file or an unexpected failure reaches main as an exception; it ends
// the program with a message and status 1 rather than an abort.
int main(int argc, char *argv[])
try {
   // NOLINTNEXTLINE(cppcoreguidelines-pro-bounds-pointer-arithmetic)
   const std::vector<std::string> args(argv + 1, argv + argc);

   bool withHeader = false;
   bool headerOnly = false;
   bool countOnly = false;
   uint16_t requireFlags = 0;
   uint16_t excludeFlags = 0;
   std::string outPath{};
   std::string file{};
   std::string region{};

   for (size_t i = 0; i < args.size(); i++) {
      const std::string &arg = args[i];
      if (arg == "-h") {
         withHeader = true;
      } else if (arg == "-H") {
         headerOnly = true;
      } else if (arg == "-c") {
         countOnly = true;
      } else if (arg == "-f" || arg == "-F") {
         if (++i == args.size()) {
            std::cerr << "ramdump: " << arg << " needs a value\n";
            return 1;
         }
         uint16_t value = 0;
         if (!ParseFlag(args[i], value)) {
            std::cerr << "ramdump: invalid FLAG value '" << args[i] << "'\n";
            return 1;
         }
         (arg == "-f" ? requireFlags : excludeFlags) = value;
      } else if (arg == "-o") {
         if (++i == args.size()) {
            std::cerr << "ramdump: -o needs a file name\n";
            return 1;
         }
         outPath = args[i];
      } else if (arg == "--help") {
         Usage();
         return 0;
      } else if (!arg.empty() && arg[0] == '-') {
         std::cerr << "ramdump: unknown option '" << arg << "'\n";
         return 1;
      } else if (file.empty()) {
         file = arg;
      } else {
         region = arg;
      }
   }

   if (file.empty()) {
      Usage();
      return 1;
   }

   std::unique_ptr<FILE, int (*)(FILE *)> owned(outPath.empty() ? nullptr : std::fopen(outPath.c_str(), "w"),
                                                std::fclose);
   if (!outPath.empty() && !owned) {
      std::cerr << "ramdump: cannot write " << outPath << "\n";
      return 1;
   }
   SamWriter writer(owned ? owned.get() : stdout);
   // Status 1 when the output could not be written, so that a full disk does not
   // pass for an empty result.
   const auto finish = [&writer, &owned, &outPath]() {
      if (writer.Finish() && (!owned || std::fclose(owned.release()) == 0))
         return 0;
      const int error = writer.error != 0 ? writer.error : errno;
      std::cerr << "ramdump: cannot write " << (outPath.empty() ? "output" : outPath) << ": " << std::strerror(error)
                << "\n";
      return 1;
   };

   auto ram = RAMFile::Open(file);
   if (!ram) {
      std::cerr << "ramdump: cannot open " << file << "\n";
      return 1;
   }

   if (headerOnly) {
      WriteHeader(*ram, writer);
      return finish();
   }

   if (withHeader && !countOnly)
      WriteHeader(*ram, writer);

   // Counting with no FLAG filter never has to decode a record.
   if (countOnly && requireFlags == 0 && excludeFlags == 0) {
      writer.Int(ramntuplescan(*ram, region.c_str(), nullptr));
      writer.EndLine();
      return finish();
   }

   RecordReader records(ram->GetReader());
   QualityBlockReader quals(*ram);
   NameBlockReader names(*ram);
   SeqBlockReader seqs(*ram);
   Long64_t kept = 0;

   ramntuplescan(*ram, region.c_str(), [&](Long64_t row) {
      auto &rec = records(row);
      const uint16_t flag = rec.GetFLAG();
      if ((flag & requireFlags) != requireFlags || (flag & excludeFlags))
         return;
      kept++;
      if (!countOnly) {
         const auto r = static_cast<ROOT::NTupleSize_t>(row);
         WriteRecord(*ram, names.Get(r), rec, seqs.Get(rec, r), quals.Get(rec, r), writer);
      }
   });

   if (countOnly) {
      writer.Int(kept);
      writer.EndLine();
   }

   return finish();
} catch (const std::exception &e) {
   std::cerr << "ramdump: " << e.what() << "\n";
   return 1;
}
