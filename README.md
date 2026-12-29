# pfp-rlbwt

This repository contains a C++ library that computes the run-length encoded Burrows-Wheeler transform (BWT) of a text.
The BWT is a permutation of the text, and the run-length encoding stores each maximal block of equal symbols (run) as
one entry. The library uses prefix-free parsing [1, 2]. The repository also contains a compressor that is based on the
library.

- **pfp_rlbwt** (`pfp_rlbwt::build`) computes the runs of the BWT in parallel. The text can have symbols of 1 to 8
  bytes. It is read from a file, from memory or from a FASTA file. `pfp_rlbwt::build_reversed` then computes the same
  output for the reversed text without reading the text again.
- **pfp-rlbwt** is the command-line tool that writes the runs of a file.
- **pfp-rlbwt-comp** (`pfp_rlbwt_comp`) compresses a text or a FASTA file by storing its run-length encoded BWT, and
  restores it in parallel.

The library can also compute the BWT, the suffix array (SA) and the array of longest common prefixes (LCP) with one
value per position. For the runs, it can compute samples of these arrays: the SA values at the starts and ends of the
runs, and the LCP values at the starts of the runs.

The runs are written to a runs file in a plain or a compressed format. The directory `rlbwt/` of
[string-utils](https://github.com/LukasNalbach/string-utils) contains the readers of both formats. They read a runs file
sequentially or with random access, on the disk or in RAM.

## Contents

- [Build](#build)
- [Command-line tools](#command-line-tools)
- [C++ usage](#c-usage)
- [Tests](#tests)
- [References](#references)
- [License](#license)

## Build

Requirements: a C++20 compiler (GCC 13 or later, Clang 18 or later), CMake 3.21 or later and OpenMP.

```shell
git clone https://github.com/LukasNalbach/pfp-rlbwt.git
cd pfp-rlbwt
cmake -B build
cmake --build build -j
```

`cmake` downloads the submodules [string-utils](https://github.com/LukasNalbach/string-utils) and
[move-data-structure](https://github.com/LukasNalbach/move-data-structure). The command-line tools are written to
`build/cli/` and the tests to `build/tests/`.

| Option | Default | Description |
| --- | --- | --- |
| `PFP_RLBWT_BUILD_CLI` | `ON` if pfp-rlbwt is the top-level project, else `OFF` | build `pfp-rlbwt` |
| `PFP_RLBWT_BUILD_COMP`, `PFP_RLBWT_BUILD_COMP_CLI` | `ON` if pfp-rlbwt is the top-level project, else `OFF` | build the compressor library `pfp_rlbwt_comp` and `pfp-rlbwt-comp` |
| `PFP_RLBWT_BUILD_TESTS` | `OFF` | build the tests |

The [README of string-utils](https://github.com/LukasNalbach/string-utils#options-and-environment-variables) describes
further options and environment variables, e.g. `PFP_RLBWT_MARCH_NATIVE`, `PFP_RLBWT_MARCH` (for programs that run on
other CPUs), `PFP_RLBWT_STATIC_RUNTIME` and `PFP_RLBWT_TMPDIR`.

### macOS

Apple Clang does not include an OpenMP runtime. Install LLVM's `libomp` and the build tools with
[Homebrew](https://brew.sh):

```shell
brew install cmake ninja libomp
```

The compiler is part of Xcode and of the Command Line Tools, which `xcode-select --install` installs. Version 26 or
later is required.

Then build as described above. CMake finds `libomp` if it was installed with Homebrew or MacPorts. For any other
installation, pass its directory with `-DOpenMP_ROOT=<prefix>`. The README of
[string-utils](https://github.com/LukasNalbach/string-utils#macos) describes the differences from Linux. The build was
tested on Apple silicon with Apple Clang 21 (macOS 26).

## Command-line tools

`<tool> -h` prints all options of a tool.

### pfp-rlbwt

`pfp-rlbwt` writes the runs of the BWT of a file to `<input_file>.bwt-run-data`:

```shell
pfp-rlbwt -p 8 -format compressed -sa -lcp text.txt
```

- `-p` sets the number of threads.
- `-format compressed` selects the compressed format. The default is the plain format.
- `-sa` and `-lcp` also write the SA samples and the LCP samples to this file.
- `-full-sa` also writes the suffix array.

The file can be compressed with gzip or bgzip. It can also be an [AGC](https://github.com/refresh-bio/agc) archive,
which is read like a FASTA file with all samples in the order of `agc listset`. The options `-agc-samples <names>` and
`-agc-exclude <names>` select samples or leave samples out. The compressed file is decompressed while it is read, and
nothing is unpacked to the disk.

```shell
pfp-rlbwt genome.fa.gz
pfp-rlbwt -agc-exclude 'GRCh38*,chm13*' genomes.agc
```

**FASTA files.** By default (`-fasta auto`), files that start like FASTA files are read in the FASTA mode. `-fasta on`
or `-fasta off` switches this mode on or off. In this mode, the text is changed as follows:

- The symbols are converted to upper case.
- Each header line and each run of symbols outside the alphabet of `-A` are replaced with one separator symbol (`0x7F`).
  The default alphabet contains every printable character.
- The lines before the first header line and the carriage returns are removed.

**Mapped bytes.** The file may contain every byte value. If a byte below 2 (`pfp_rlbwt::min_symbol`) occurs, the
distinct bytes are mapped to 2, 3, ... in increasing order. If more than 254 distinct bytes occur, they are mapped to
16-bit symbols. The BWT then consists of the mapped symbols.

The runs file contains this map in the section `section_byte_map`, which `rlbwt::byte_map::load` reads. The section
starts with the symbol of the smallest byte (64 bits). The distinct bytes in increasing order follow, with one byte
each.

### pfp-rlbwt-comp

`pfp-rlbwt-comp` compresses a file into `<input_file>.rlbwt` and restores it with `-d`:

```shell
pfp-rlbwt-comp -p 16 text.txt
pfp-rlbwt-comp -d -p 16 -o restored.txt text.txt.rlbwt
```

A FASTA file is stored as its sequences, its header lines and its line layout. The option `-fasta on|off|auto` switches
this on or off.

## C++ usage

Add pfp-rlbwt to a CMake project and link the target `pfp_rlbwt`:

```cmake
add_subdirectory(pfp-rlbwt/ EXCLUDE_FROM_ALL)
target_link_libraries(<target> PRIVATE pfp_rlbwt)
```

To use the compressor, set `PFP_RLBWT_BUILD_COMP` to `ON` and link the target `pfp_rlbwt_comp`.

### Runs of the BWT

This program computes the BWT runs of a text in a file, with the SA and LCP samples, and reads them:

```cpp
#include <fstream>
#include <iostream>
#include <string>
#include <pfp_rlbwt/pfp_rlbwt.hpp>
#include <rlbwt/readers.hpp>

int main()
{
    // the text abaababaab in a file, read with 2 threads
    std::ofstream("text.txt") << "abaababaab";
    pfp_rlbwt::file_source<uint8_t> text("text.txt");
    pfp_rlbwt::params prm;
    prm.num_threads = 2;
    prm.write_sa_samples = prm.write_lcp_samples = true;
    pfp_rlbwt::result res = pfp_rlbwt::build(text, "text.txt", prm);
    std::cout << res.n_with_terminator << " " << res.r << std::endl; // 11 5

    // the runs of the BWT of T$ = abaababaab$, with $ = 0
    pfp_rlbwt::run_data_file data;
    data.open(std::string("text.txt") + pfp_rlbwt::ext_runs);
    pfp_rlbwt::run_stream runs(data);
    pfp_rlbwt::run_record run;
    while (!runs.done()) {
        runs.next(run);
        std::cout << (run.symbol == pfp_rlbwt::terminator ? '$'
            : char(run.symbol)) << run.length << " (" << run.sa_start << ", "
            << run.sa_end << ", " << run.lcp << ") ";
    }
    std::cout << std::endl;
    // b3 (10, 2, 0) a1 (8, 8, 1) b1 (5, 5, 2) $1 (0, 0, 5) a5 (3, 4, 3)

    // random access on the disk and in RAM
    pfp_rlbwt::plain_disk_reader disk(data);
    std::cout << disk.run_of(7) << " " << disk.length(4) << std::endl; // 4 5
    pfp_rlbwt::packed_ram_reader packed(data, 2);
    std::cout << packed.run(1).start << " " << packed.sa_end(0) << std::endl; // 3 2
}
```

### Runs of the reversed text

This program computes the BWT runs of a text and of the reversed text. `build` writes the prefix-free parsing of the
reversed text to the file `reversed_parsing_file`. `build_reversed` reads this file and removes it:

```cpp
#include <iostream>
#include <string>
#include <pfp_rlbwt/pfp_rlbwt.hpp>

int main()
{
    std::string T = "abaababaabb";
    pfp_rlbwt::memory_source<uint8_t> text((const uint8_t*) T.data(), T.size());
    pfp_rlbwt::params prm;
    prm.num_threads = 2;
    prm.reversed_parsing_file = "reversed.parsing";
    std::cout << pfp_rlbwt::build(text, "text", prm).r << std::endl; // 6

    // the runs of the BWT of bbaababaaba$
    std::cout << pfp_rlbwt::build_reversed<uint8_t>(
        "reversed.parsing", "reversed", prm).r << std::endl; // 8
}
```

### Compressor

```cpp
#include <iostream>
#include <string>
#include <pfp_rlbwt/comp/pfp_rlbwt_comp.hpp>

int main()
{
    std::string T = "abaababaab";
    pfp_rlbwt::comp::byte_text text((const uint8_t*) T.data(), T.size());

    // compress T from memory with 2 threads, restore it with 4 threads
    pfp_rlbwt::comp::compress(text, "text.rlbwt", { .num_threads = 2 });
    std::string restored =
        pfp_rlbwt::comp::decompress("text.rlbwt", { .num_threads = 4 });
    std::cout << (restored == T) << std::endl; // 1
}
```

## Tests

```shell
cmake -B build -DPFP_RLBWT_BUILD_TESTS=ON
cmake --build build
build/tests/test-pfp-rlbwt
build/tests/test-pfp-rlbwt-wide
build/tests/test-pfp-rlbwt-comp
```

The tests check the functions with random inputs. These environment variables control them:

- `PFP_RLBWT_TEST_SECONDS`: the maximum time per function in seconds (default: 10)
- `PFP_RLBWT_TEST_ITERATIONS`: the maximum number of inputs per function (default: 1000)
- `PFP_RLBWT_TEST_SEED`: the seed of the inputs. A failed test prints its seed; run the test with this seed to repeat
  its inputs.

## References

[1] Christina Boucher, Travis Gagie, Alan Kuhnle, Ben Langmead, Giovanni Manzini and Taher Mun. Prefix-free parsing for
building big BWTs. Algorithms for Molecular Biology 14, 2019.

[2] Marco Oliva, Travis Gagie and Christina Boucher. Recursive prefix-free parsing for building big BWTs. In Data
Compression Conference (DCC), 2023.

## License

This project is licensed under the MIT License, see [LICENSE](LICENSE). The submodules in [external/](external/) have
their own licenses.
