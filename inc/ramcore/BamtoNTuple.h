#ifndef RAMCORE_BAMTONTUPLE_H
#define RAMCORE_BAMTONTUPLE_H

#include <cstdint>

/// Converts a BAM file to RAM. False when the input cannot be opened or read
/// to its end or the output cannot be created; a failed conversion leaves no
/// output file.
[[nodiscard]] bool bamtoramntuple(const char *bamfile, const char *treefile, bool split, bool cache,
                                  int compression_algorithm, uint32_t quality_policy);

#endif // RAMCORE_BAMTONTUPLE_H