#include <igv/igv.hpp>

int main() {
    const auto assembly = igv::Assembly::builtin("hg38");
    return assembly.length("chr1") == 248956422 ? 0 : 1;
}
