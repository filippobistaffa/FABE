#include "main.hpp"

#include <filesystem>   // std::filesystem::exists
#include <chrono>       // time measurement
#include <numeric>      // accumulate
#include <string.h>     // strcmp
#include <cstdlib>      // strtod
#include <cmath>        // isfinite
#include <unistd.h>     // getopt
#include <algorithm>    // reverse
#include <random>       // shuffle
#include <fstream>      // ofstream

#include "be.hpp"
#include "io.hpp"
#include "log.hpp"
#include "order.hpp"
#include "conversion.hpp"

// fmt library
#include <fmt/core.h>
#include <fmt/ranges.h>
#include <fmt/chrono.h>

// json library
#include "json.hpp"

// print tables after parsing
//#define PRINT_TABLES

// export dot representation of created automata
//#define EXPORT_AUTOMATA_DOT

bool parallel = false;
size_t total_states = 0;
size_t total_keys = 0;

static inline void print_usage(const char *bin) {

    fmt::print(stderr, "Usage: {} [-h] [-a bub|brz|hop] [-i bound] [-o wmf|mf|miw|md|random|*.pt|*.vo] ", bin);
    fmt::print(stderr, "[-t unique|random] [-s seed] [-O order] [-P pseudotree] [-J json] [-m mapvars] [-q quantisation] [-r] -f instance\n");
}

static inline bool valid_mmap_order(std::vector<size_t> const &order, std::vector<size_t> const &domains,
                                    std::vector<char> const &is_sum) {

    bool map_seen = false;

    for (auto var : order) {
        if (domains[var] == 1) {
            continue;
        }
        if (!is_sum[var]) {
            map_seen = true;
        } else if (map_seen) {
            return false;
        }
    }

    return true;
}

int main(int argc, char *argv[]) {

    fa_minimization_algorithm = FA_MIN_BUBENZER;
    value tolerance = 0;
    size_t ibound = 0;
    int ord_heur = O_WEIGHTED_MIN_FILL;
    int tie_heur = T_UNIQUENESS;
    char *instance = nullptr;
    char *pt_in = nullptr;
    char *vo_in = nullptr;
    char *vo_out = nullptr;
    char *pt_out = nullptr;
    char *map_in = nullptr;
    char *json_out = nullptr;
    size_t seed = time(nullptr);
    bool print_red = false;
    value quantisation = 0;
    int opt;

    while ((opt = getopt(argc, argv, "a:i:f:o:t:s:O:m:P:J:q:hr")) != -1) {
        switch (opt) {
            case 'a':
                if (strcmp(optarg, "bub") == 0) {
                    fa_minimization_algorithm = FA_MIN_BUBENZER;
                } else if (strcmp(optarg, "brz") == 0) {
                    fa_minimization_algorithm = FA_MIN_BRZOZOWSKI;
                } else if (strcmp(optarg, "hop") == 0) {
                    fa_minimization_algorithm = FA_MIN_HOPCROFT;
                } else {
                    fmt::print(stderr, "{}: invalid minimisation algorithm -- '{}'\n", argv[0], optarg);
                    print_usage(argv[0]);
                    return EXIT_FAILURE;
                }
                continue;
            case 'i':
                ibound = std::max(0, atoi(optarg));
                continue;
            case 'f':
                if (std::filesystem::exists(optarg)) {
                    instance = optarg;
                } else {
                    fmt::print(stderr, "{}: file not found -- '{}'\n", argv[0], optarg);
                    print_usage(argv[0]);
                    return EXIT_FAILURE;
                }
                continue;
            case 'o':
                if (strcmp(optarg, "wmf") == 0) {
                    ord_heur = O_WEIGHTED_MIN_FILL;
                } else if (strcmp(optarg, "mf") == 0) {
                    ord_heur = O_MIN_FILL;
                } else if (strcmp(optarg, "miw") == 0) {
                    ord_heur = O_MIN_INDUCED_WIDTH;
                } else if (strcmp(optarg, "md") == 0) {
                    ord_heur = O_MIN_DEGREE;
                } else if (strcmp(optarg, "random") == 0) {
                    ord_heur = O_RANDOM;
                } else if (std::filesystem::exists(optarg)) {
                    if (std::filesystem::path(optarg).extension() == ".vo") {
                        vo_in = optarg;
                    } else {
                        pt_in = optarg;
                    }
                } else {
                    fmt::print(stderr, "{}: file not found -- '{}'\n", argv[0], optarg);
                    print_usage(argv[0]);
                    return EXIT_FAILURE;
                }
                continue;
            case 't':
                if (strcmp(optarg, "unique") == 0) {
                    tie_heur = T_UNIQUENESS;
                } else if (strcmp(optarg, "random") == 0) {
                    tie_heur = T_RANDOM;
                } else {
                    fmt::print(stderr, "{}: tie-breaking heuristic not valid -- '{}'\n", argv[0], optarg);
                    print_usage(argv[0]);
                    return EXIT_FAILURE;
                }
                continue;
            case 's':
                seed = atoi(optarg);
                continue;
            case 'r':
                print_red = true;
                continue;
            case 'O':
                vo_out = optarg;
                continue;
            case 'P':
                pt_out = optarg;
                continue;
            case 'J':
                json_out = optarg;
                continue;
            case 'm':
                if (std::filesystem::exists(optarg)) {
                    map_in = optarg;
                } else {
                    fmt::print(stderr, "{}: file not found -- '{}'\n", argv[0], optarg);
                    print_usage(argv[0]);
                    return EXIT_FAILURE;
                }
                continue;
            case 'q': {
                char *endptr = nullptr;
                double val = std::strtod(optarg, &endptr);
                if (endptr == optarg || *endptr != '\0' || !std::isfinite(val) || val < 0) {
                    fmt::print(stderr, "{}: invalid quantisation value -- '{}'\n", argv[0], optarg);
                    print_usage(argv[0]);
                    return EXIT_FAILURE;
                }
                quantisation = static_cast<value>(val);
                continue;
            }
            case 'h':
            default :
                print_usage(argv[0]);
                return EXIT_FAILURE;
        }
    }

    if (!instance) {
        fmt::print(stderr, "{}: instance not specified!\n", argv[0]);
        print_usage(argv[0]);
        return EXIT_FAILURE;
    }

    log_line("-");
    log_title("Finite-State Automata Bucket Elimination (FABE)");
    log_title("https://github.com/filippobistaffa/FABE");
    log_line();
    log_fmt("Instance", instance);
    int inst_type;

    if (strstr(instance, "wcsp")) {
        log_fmt("Instance type", "WCSP");
        //log_fmt("Bucket elimination algorithm", "MIN-SUM");
        inst_type = WCSP;
        quantisation = 0;
    } else {
        log_fmt("Instance type", fmt::format("UAI ({})", map_in ? "MMAP" : "MAP"));
        //log_fmt("Bucket elimination algorithm", "MIN-SUM with -log()");
        inst_type = MPE;
    }

    std::string algorithms[] = { "Hopcroft", "Brzozowski", "Bubenzer" };
    log_fmt("Automata minimisation algorithm", algorithms[fa_minimization_algorithm]);
    log_fmt("I-bound", (ibound == 0) ? "inf" : fmt::format("{}", ibound));

    if (quantisation > 0) {
        log_fmt("Precision", 1 / quantisation);
    } else {
        log_fmt("Precision", "-");
    }

    //log_fmt("Tolerance", tolerance);
    //log_fmt("Parallel mode", parallel ? "Enabled" : "Disabled");

    // look for a known threshold to remove rows
    value threshold = std::numeric_limits<value>::max();

    for (size_t i = 0; i < N_DATASETS; ++i) {
        if (strstr(instance, datasets[i]) != NULL) {
            threshold = thresholds[i];
        }
    }

    log_fmt("Thresholds value", threshold);

    auto [ domains, adj ] = read_domains_adj(instance, inst_type);
    std::vector<char> is_sum;

    if (map_in) {
        if (ibound) {
            fmt::print(stderr, "{}: -i is not supported together with -m\n", argv[0]);
            return EXIT_FAILURE;
        }
        is_sum = read_map_vars(map_in, domains.size());
        log_fmt("MAP file", map_in);
        log_fmt("SUM variables", fmt::format("{}/{}", std::count(is_sum.begin(), is_sum.end(), 1), domains.size()));
    } else {
        log_fmt("Variables", domains.size());
    }
    //print_adj(adj);
    //fmt::print("\n");

    log_fmt("Seed", seed);
    std::string ord_heur_names[] = { "WEIGHTED-MIN-FILL", "MIN-FILL", "MIN-INDUCED-WIDTH", "MIN-DEGREE" };
    std::string tie_heur_names[] = { "MIN-UNIQUENESS", "RANDOM" };
    std::vector<size_t> order;
    auto start_t = std::chrono::high_resolution_clock::now();

    if (pt_in) {
        log_fmt("Variable order heuristic", pt_in);
        order = read_pseudotree(pt_in, domains);
        /*if (!is_sum.empty() && !valid_mmap_order(order, domains, is_sum)) {
            fmt::print(stderr, "{}: the order in '{}' eliminates a MAP variable before a SUM variable\n", argv[0], pt_in);
            return EXIT_FAILURE;
        }*/
    } else if (vo_in) {
        log_fmt("Variable order heuristic", vo_in);
        order = read_order(vo_in, domains);
    } else {
        srand(seed);
        if (ord_heur == O_RANDOM) {
            log_fmt("Variable order heuristic", "RANDOM");
            order.resize(domains.size());
            std::iota(order.begin(), order.end(), 0);
            std::shuffle(order.begin(), order.end(), std::default_random_engine{seed});
            if (!is_sum.empty()) {
                std::stable_partition(order.begin(), order.end(), [&](size_t var) { return is_sum[var]; });
            }
        } else {
            log_fmt("Variable order heuristic", ord_heur_names[ord_heur]);
            log_fmt("Tie-breaking heuristic", tie_heur_names[tie_heur]);
            order = greedy_order(adj, ord_heur, tie_heur, is_sum);
        }
    }

    //fmt::print("Order: {}\n", order);
    std::reverse(order.begin(), order.end());
    std::vector<size_t> pos(order.size());
    for (size_t i = 0; i < order.size(); ++i) {
        pos[order[i]] = i;
    }

    std::chrono::duration<double> runtime = std::chrono::high_resolution_clock::now() - start_t;
    const auto order_runtime = runtime;
    log_fmt("Order computation runtime", fmt::format("{:%T}", runtime));
    start_t = std::chrono::high_resolution_clock::now();
    const auto iw = induced_width(adj, order);
    log_fmt("Induced width", iw);

    if (vo_out || pt_out) {
        if (vo_out) {
            export_order(order, domains, vo_out);
            log_fmt("Order file", vo_out);
        }
        if (pt_out) {
            export_pseudotree(order, adj, domains, pt_out);
            log_fmt("Pseudo tree file", pt_out);
        }
        log_line();
        return EXIT_SUCCESS;
    }

    auto tables = read_tables(instance, inst_type, pos, threshold);

    #ifdef PRINT_TABLES
    fmt::print("\n");
    for (auto const &table : tables) {
        print_table(table);
        fmt::print("\n");
    }
    #endif

    std::vector<automata> automatas(tables.size());
    double total_rows = 0;
    double actual_rows = 0;
    value total_error = 0;

    #pragma omp parallel for schedule(dynamic) if (parallel)
    for (size_t i = 0; i < tables.size(); ++i) {
        auto [ a, error ] = compute_automata(tables[i], tolerance);
        automatas[i] = std::move(a);
        total_error += error;
        actual_rows += automatas[i].rows.size();
        total_rows += accumulate(automatas[i].domains.begin(),
                     automatas[i].domains.end(),
                     1, std::multiplies<size_t>());
    }

    log_string("Value redundancy", fmt::format("{}/{} ({:.3f})", total_rows - actual_rows, total_rows, 1 - actual_rows / total_rows));

    #ifdef EXPORT_AUTOMATA_DOT
    for (auto const &a : automatas) {
        automata_dot(a, "dot");
    }
    #endif

    auto buckets = compute_buckets(std::move(automatas), pos);

    log_line();

    if (print_red) {
        exit(0);
    }

    const auto optimal = bucket_elimination(buckets, order, pos, domains, ibound, is_sum, quantisation);
    runtime = std::chrono::high_resolution_clock::now() - start_t;
    if (inst_type == WCSP) {
        log_fmt("Solution value", optimal);
    } else {
        log_fmt("Solution value (-log)", fmt::format("{:.3f} ({:.3f})", exp(-(optimal)), optimal));
    }
    if (total_error != 0) {
        log_string("Optimality gap", fmt::format("{} ({:3f}%)", total_error, 100 * (total_error) / optimal));
    }
    log_fmt("Bucket elimination runtime", fmt::format("{:%T}", runtime));
    log_line();

    // export json if necessary
    #define JSON_FIELD(VAR) {#VAR, VAR}
    if (json_out) {
        nlohmann::json json;
        json["input"] = {
            JSON_FIELD(instance),
            JSON_FIELD(seed),
            JSON_FIELD(ibound),
            JSON_FIELD(quantisation),
            { "induced_width", iw },
            { "order", pt_in ? pt_in : (vo_in ? vo_in : ord_heur_names[ord_heur]) },
            { "redundancy", 1 - (actual_rows / total_rows) }
        };
        if (map_in) {
            json["input"]["sum_variables"] = std::count(is_sum.begin(), is_sum.end(), 1);
            json["input"]["marginal"] = map_in;
        }
        json["output"] = {
            { "order_runtime", order_runtime.count() },
            { "be_runtime", runtime.count() },
            { "solution", inst_type == WCSP ? optimal : exp(-(optimal)) },
            JSON_FIELD(total_states),
            JSON_FIELD(total_keys),
        };
        std::ofstream of(json_out);
        of << json.dump(2);
        of.close();
    }

    return EXIT_SUCCESS;
}
