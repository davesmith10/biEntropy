#include <cmath>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>

static void print_usage(const char* prog) {
    std::printf("Usage: %s [OPTIONS] BINARY_STRING\n", prog);
    std::printf("       %s [OPTIONS] --text \"CHARACTER STRING\"\n", prog);
    std::printf("\nCompute the approximate entropy of a finite binary string.\n");
    std::printf("\nInput modes:\n");
    std::printf("  BINARY_STRING       Direct binary string of '0'/'1' characters\n");
    std::printf("  --text STRING       Convert text to binary (8 bits per char, MSB first)\n");
    std::printf("\nAlgorithms:\n");
    std::printf("  --bien      BiEn(s)  — power-law weighted (string length <= 32)\n");
    std::printf("  --tresbien  TresBiEn(s) — logarithmic weighted (default)\n");
    std::printf("  --both      Compute and display both\n");
    std::printf("\nOutput:\n");
    std::printf("  --scalar    Emit only the result value (useful for pipes)\n");
    std::printf("\nOther:\n");
    std::printf("  --help      Show this help message\n");
    std::printf("\nExamples:\n");
    std::printf("  %s --both 01010101\n", prog);
    std::printf("  %s --tresbien --text \"hello world\"\n", prog);
    std::printf("  %s --scalar 01010101 | awk '{print $1 > 0.5}'\n", prog);
}

// Convert a text string to a vector of bits (8 bits per char, MSB first).
static std::vector<uint8_t> text_to_bits(const char* text) {
    std::vector<uint8_t> bits;
    for (int i = 0; text[i] != '\0'; ++i) {
        unsigned char c = static_cast<unsigned char>(text[i]);
        for (int bit = 7; bit >= 0; --bit) {
            bits.push_back((c >> bit) & 1u);
        }
    }
    return bits;
}

static double shannon_entropy(double p) {
    if (p <= 0.0 || p >= 1.0) return 0.0;
    return -p * std::log2(p) - (1.0 - p) * std::log2(1.0 - p);
}

// Check if s has a period of length P (s[i] == s[i+P] for all valid i)
static bool has_period(const std::vector<uint8_t>& s, int P) {
    int n = static_cast<int>(s.size());
    for (int i = 0; i + P < n; ++i) {
        if (s[i] != s[i + P]) return false;
    }
    return true;
}

struct BiEntropyResult {
    double value;
    const char* periodicity; // "periodic", "aperiodic", "nperiodic"
};

static BiEntropyResult compute_bien(const std::vector<uint8_t>& input) {
    int n = static_cast<int>(input.size());

    if (n == 1) {
        // Single bit: only the string itself, no derivatives possible.
        // BiEn is 0 (perfectly ordered), periodicity: trivially periodic.
        return {0.0, "periodic"};
    }

    std::vector<uint8_t> d(input);

    double weighted_sum = 0.0;
    double weight_total = 0.0;

    // k = 0 to n-2: derivative level
    for (int k = 0; k <= n - 2; ++k) {
        int len = n - k; // length of current derivative
        int ones = 0;
        for (int i = 0; i < len; ++i) ones += d[i];

        double p = static_cast<double>(ones) / len;
        double H = shannon_entropy(p);
        double w = std::exp2(static_cast<double>(k)); // 2^k
        weighted_sum += H * w;
        weight_total += w;

        // Compute next derivative (XOR adjacent) in-place
        if (k < n - 1) {
            for (int i = 0; i < len - 1; ++i) {
                d[i] = d[i] ^ d[i + 1];
            }
        }
    }

    double result = (weight_total > 0.0) ? weighted_sum / weight_total : 0.0;

    // Last derivative d_{n-1} is the single element d[0] after all iterations
    const char* periodicity;
    if (d[0] == 1) {
        periodicity = "aperiodic";
    } else {
        // Check if truly periodic
        bool periodic = false;
        for (int P = 1; P <= n / 2; ++P) {
            if (has_period(input, P)) { periodic = true; break; }
        }
        periodicity = periodic ? "periodic" : "nperiodic";
    }

    return {result, periodicity};
}

static BiEntropyResult compute_tresbien(const std::vector<uint8_t>& input) {
    int n = static_cast<int>(input.size());

    if (n == 1) {
        return {0.0, "periodic"};
    }

    std::vector<uint8_t> d(input);

    double weighted_sum = 0.0;
    double weight_total = 0.0;

    for (int k = 0; k <= n - 2; ++k) {
        int len = n - k;
        int ones = 0;
        for (int i = 0; i < len; ++i) ones += d[i];

        double p = static_cast<double>(ones) / len;
        double H = shannon_entropy(p);
        double w = std::log2(static_cast<double>(k + 2));
        weighted_sum += H * w;
        weight_total += w;

        if (k < n - 1) {
            for (int i = 0; i < len - 1; ++i) {
                d[i] = d[i] ^ d[i + 1];
            }
        }
    }

    double result = (weight_total > 0.0) ? weighted_sum / weight_total : 0.0;

    const char* periodicity;
    if (d[0] == 1) {
        periodicity = "aperiodic";
    } else {
        bool periodic = false;
        for (int P = 1; P <= n / 2; ++P) {
            if (has_period(input, P)) { periodic = true; break; }
        }
        periodicity = periodic ? "periodic" : "nperiodic";
    }

    return {result, periodicity};
}

static void print_result(const char* algo_name, const char* input_str, int n,
                          const BiEntropyResult& res, double elapsed_us, int mem_bytes,
                          bool scalar) {
    if (scalar) {
        std::printf("%.6f\n", res.value);
        return;
    }
    std::printf("Algorithm:    %s\n", algo_name);
    std::printf("Input:        %s\n", input_str);
    std::printf("Length:       %d\n", n);
    std::printf("Result:       %.6f\n", res.value);
    std::printf("Periodicity:  %s\n", res.periodicity);
    std::printf("Time:         %.3f us\n", elapsed_us);
    std::printf("Memory:       %d bytes (working set)\n", mem_bytes);
}

int main(int argc, char* argv[]) {
    bool do_bien = false;
    bool do_tresbien = false;
    bool scalar = false;
    const char* input_str = nullptr;
    const char* text_input = nullptr; // set when --text is used

    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--help") == 0 || std::strcmp(argv[i], "-h") == 0) {
            print_usage(argv[0]);
            return 0;
        } else if (std::strcmp(argv[i], "--bien") == 0) {
            do_bien = true;
        } else if (std::strcmp(argv[i], "--tresbien") == 0) {
            do_tresbien = true;
        } else if (std::strcmp(argv[i], "--both") == 0) {
            do_bien = true;
            do_tresbien = true;
        } else if (std::strcmp(argv[i], "--scalar") == 0) {
            scalar = true;
        } else if (std::strcmp(argv[i], "--text") == 0) {
            if (i + 1 >= argc) {
                std::fprintf(stderr, "Error: --text requires an argument\n");
                return 1;
            }
            text_input = argv[++i];
        } else if (argv[i][0] == '-') {
            std::fprintf(stderr, "Error: Unknown option '%s'\n", argv[i]);
            return 1;
        } else {
            if (input_str != nullptr) {
                std::fprintf(stderr, "Error: Multiple binary strings provided\n");
                return 1;
            }
            input_str = argv[i];
        }
    }

    if (text_input != nullptr && input_str != nullptr) {
        std::fprintf(stderr, "Error: Cannot use --text and a binary string together\n");
        return 1;
    }

    // Default to TresBiEn if neither specified
    if (!do_bien && !do_tresbien) {
        do_tresbien = true;
    }

    std::vector<uint8_t> bits;
    std::string display_input; // what to show in output
    int n = 0;

    if (text_input != nullptr) {
        // --text mode: convert character string to binary stream
        if (std::strlen(text_input) == 0) {
            std::fprintf(stderr, "Error: Empty text string\n");
            return 1;
        }
        bits = text_to_bits(text_input);
        n = static_cast<int>(bits.size());
        display_input = std::string("\"") + text_input + "\" (" + std::to_string(n) + " bits)";
    } else {
        // Binary string mode
        if (input_str == nullptr) {
            std::fprintf(stderr, "Error: No input provided\n");
            print_usage(argv[0]);
            return 1;
        }
        n = static_cast<int>(std::strlen(input_str));
        if (n == 0) {
            std::fprintf(stderr, "Error: Empty binary string\n");
            return 1;
        }
        // Validate binary string
        for (int i = 0; i < n; ++i) {
            if (input_str[i] != '0' && input_str[i] != '1') {
                std::fprintf(stderr, "Error: Invalid character '%c' at position %d (expected '0' or '1')\n",
                             input_str[i], i);
                return 1;
            }
        }
        bits.resize(n);
        for (int i = 0; i < n; ++i) {
            bits[i] = input_str[i] - '0';
        }
        display_input = input_str;
    }

    // Guard for BiEn
    if (do_bien && n > 32) {
        std::fprintf(stderr, "Error: BiEn(s) requires string length <= 32 (got %d). Use --tresbien instead.\n", n);
        return 1;
    }

    int mem_bytes = n; // working set: one vector of n uint8_t

    if (do_bien) {
        auto t0 = std::chrono::high_resolution_clock::now();
        BiEntropyResult res = compute_bien(bits);
        auto t1 = std::chrono::high_resolution_clock::now();
        double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
        print_result("BiEn", display_input.c_str(), n, res, us, mem_bytes, scalar);
    }

    if (do_bien && do_tresbien && !scalar) {
        std::printf("\n");
    }

    if (do_tresbien) {
        auto t0 = std::chrono::high_resolution_clock::now();
        BiEntropyResult res = compute_tresbien(bits);
        auto t1 = std::chrono::high_resolution_clock::now();
        double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
        print_result("TresBiEn", display_input.c_str(), n, res, us, mem_bytes, scalar);
    }

    return 0;
}
