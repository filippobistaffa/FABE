#ifndef BE_HPP_
#define BE_HPP_

#include "types.hpp"

std::vector<std::vector<automata>> compute_buckets(std::vector<automata> &&automatas, std::vector<size_t> const &pos);

value bucket_elimination(std::vector<std::vector<automata>> &buckets,
                         std::vector<size_t> const &order, std::vector<size_t> const &pos,
                         std::vector<size_t> const &domains, size_t ibound = 0,
                         std::vector<char> const &is_sum = {}, value quantisation = 0);

automata map_reduce_last_var(automata &a, std::vector<size_t> const &pos,
                             std::vector<size_t> const &domains, bool log_domain = false,
                             value quantisation = 0);

#endif