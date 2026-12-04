#pragma once
#include <array>
#include <cstdint>
#include <cstring>
#include <stdexcept>

namespace paired {
constexpr unsigned long long outer_seed=617390418202913ULL, slab_seed=823106791340619ULL,
                             branch_seed=469128530377901ULL;
inline unsigned long long stream_offset(int side,int chain) {
    return 1000000007ULL*side+1000003ULL*chain;
}
template<class FieldType>
std::array<double,2> field_id(const FieldType& field) {
    std::uint64_t sum=14695981039346656037ULL;
    for(const auto& edge:field) for(double value:edge) {
        std::uint64_t word;
        std::memcpy(&word,&value,sizeof(word));
        sum=(sum^word)*1099511628211ULL;
    }
    return {static_cast<double>(sum>>32),static_cast<double>(sum&0xffffffffULL)};
}
inline bool admit(int side,int chain,int frames) {
    return (side==4||side==6)&&chain>=0&&chain<32&&frames>=1&&frames<=32;
}
}
