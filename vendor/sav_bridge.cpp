/*
 * C bridge for savvy SAV2 reader
 * Provides a C-compatible API for Rust FFI
 */

#include "savvy-include/savvy/reader.hpp"
#include <cstring>
#include <cstdlib>
#include <memory>
#include <unordered_set>

extern "C" {

// Opaque handle types
typedef struct SavReaderHandle SavReaderHandle;
typedef struct SavVariantHandle SavVariantHandle;

// Reader wrapper
struct SavReaderHandle {
    std::unique_ptr<savvy::reader> reader;
    savvy::variant current_variant;
    std::vector<std::string> sample_names;
    std::string error_msg;
};

// Create a new SAV reader
SavReaderHandle* sav_reader_new(const char* file_path) {
    auto handle = new SavReaderHandle();
    try {
        handle->reader = std::make_unique<savvy::reader>(file_path);
        if (!handle->reader->good()) {
            handle->error_msg = "Failed to open SAV file: ";
            handle->error_msg += file_path;
            return handle;
        }
        // Cache sample names
        handle->sample_names = handle->reader->samples();
    } catch (const std::exception& e) {
        handle->error_msg = e.what();
    }
    return handle;
}

// Free reader
void sav_reader_free(SavReaderHandle* handle) {
    delete handle;
}

// Check if reader is good
int sav_reader_good(const SavReaderHandle* handle) {
    return handle && handle->reader && handle->reader->good() ? 1 : 0;
}

// Get error message
const char* sav_reader_error(const SavReaderHandle* handle) {
    if (!handle) return "Null handle";
    return handle->error_msg.c_str();
}

// Get number of samples
size_t sav_reader_sample_count(const SavReaderHandle* handle) {
    if (!handle || !handle->reader) return 0;
    return handle->sample_names.size();
}

// Get sample name by index
const char* sav_reader_sample_name(const SavReaderHandle* handle, size_t idx) {
    if (!handle || idx >= handle->sample_names.size()) return nullptr;
    return handle->sample_names[idx].c_str();
}

// Number of file header lines (key/value pairs, without the leading "##")
size_t sav_reader_header_count(const SavReaderHandle* handle) {
    if (!handle || !handle->reader) return 0;
    return handle->reader->headers().size();
}

// Header key by index
const char* sav_reader_header_key(const SavReaderHandle* handle, size_t idx) {
    if (!handle || !handle->reader || idx >= handle->reader->headers().size()) return nullptr;
    return handle->reader->headers()[idx].first.c_str();
}

// Header value by index
const char* sav_reader_header_value(const SavReaderHandle* handle, size_t idx) {
    if (!handle || !handle->reader || idx >= handle->reader->headers().size()) return nullptr;
    return handle->reader->headers()[idx].second.c_str();
}

// Subset samples - returns number of samples in subset
size_t sav_reader_subset_samples(SavReaderHandle* handle, const char** sample_ids, size_t count) {
    if (!handle || !handle->reader) return 0;

    std::unordered_set<std::string> subset;
    for (size_t i = 0; i < count; i++) {
        subset.insert(sample_ids[i]);
    }

    auto result = handle->reader->subset_samples(subset);
    handle->sample_names = result;
    return result.size();
}

// Set region bounds for indexed access
int sav_reader_set_region(SavReaderHandle* handle, const char* chrom, uint64_t start, uint64_t end) {
    if (!handle || !handle->reader) return 0;

    try {
        savvy::genomic_region region(chrom, start, end);
        handle->reader->reset_bounds(region);
        return 1;
    } catch (...) {
        handle->error_msg = "Failed to set region";
        return 0;
    }
}

// Read next variant - returns 1 on success, 0 on EOF/error
int sav_reader_read(SavReaderHandle* handle) {
    if (!handle || !handle->reader) return 0;

    handle->reader->read(handle->current_variant);
    return handle->reader->good() ? 1 : 0;
}

// Get chromosome
const char* sav_variant_chrom(const SavReaderHandle* handle) {
    if (!handle) return nullptr;
    return handle->current_variant.chrom().c_str();
}

// Get position (1-based)
uint32_t sav_variant_pos(const SavReaderHandle* handle) {
    if (!handle) return 0;
    return handle->current_variant.pos();
}

// Get variant ID
const char* sav_variant_id(const SavReaderHandle* handle) {
    if (!handle) return nullptr;
    return handle->current_variant.id().c_str();
}

// Get reference allele
const char* sav_variant_ref(const SavReaderHandle* handle) {
    if (!handle) return nullptr;
    return handle->current_variant.ref().c_str();
}

// Get number of alt alleles
size_t sav_variant_alt_count(const SavReaderHandle* handle) {
    if (!handle) return 0;
    return handle->current_variant.alts().size();
}

// Get alt allele by index
const char* sav_variant_alt(const SavReaderHandle* handle, size_t idx) {
    if (!handle || idx >= handle->current_variant.alts().size()) return nullptr;
    return handle->current_variant.alts()[idx].c_str();
}

// Get quality
float sav_variant_qual(const SavReaderHandle* handle) {
    if (!handle) return 0.0f;
    return handle->current_variant.qual();
}

// Check if variant has a specific FORMAT field
int sav_variant_has_format(const SavReaderHandle* handle, const char* key) {
    if (!handle) return 0;

    for (const auto& f : handle->current_variant.format_fields()) {
        if (f.first == key) return 1;
    }
    return 0;
}

// Get GT (genotype) data - returns array of int8_t allele values
// Output: gt_data should be pre-allocated with size = sample_count * ploidy
// Returns ploidy on success, 0 on failure
size_t sav_variant_get_gt(const SavReaderHandle* handle, int8_t* gt_data, size_t max_size) {
    if (!handle || !gt_data) return 0;

    std::vector<int8_t> gt;
    if (!handle->current_variant.get_format("GT", gt)) {
        return 0;
    }

    size_t copy_size = std::min(gt.size(), max_size);
    std::memcpy(gt_data, gt.data(), copy_size);

    size_t sample_count = handle->sample_names.size();
    return sample_count > 0 ? gt.size() / sample_count : 0;
}

// Get DP (depth) data - returns array of int32_t values
// Output: dp_data should be pre-allocated with size = sample_count
// Returns 1 on success, 0 on failure
int sav_variant_get_dp(const SavReaderHandle* handle, int32_t* dp_data, size_t max_size) {
    if (!handle || !dp_data) return 0;

    std::vector<int32_t> dp;
    if (!handle->current_variant.get_format("DP", dp)) {
        return 0;
    }

    size_t copy_size = std::min(dp.size(), max_size);
    std::memcpy(dp_data, dp.data(), copy_size * sizeof(int32_t));
    return 1;
}

// Get GQ (genotype quality) data - returns array of int32_t values
// Output: gq_data should be pre-allocated with size = sample_count
// Returns 1 on success, 0 on failure
int sav_variant_get_gq(const SavReaderHandle* handle, int32_t* gq_data, size_t max_size) {
    if (!handle || !gq_data) return 0;

    std::vector<int32_t> gq;
    if (!handle->current_variant.get_format("GQ", gq)) {
        return 0;
    }

    size_t copy_size = std::min(gq.size(), max_size);
    std::memcpy(gq_data, gq.data(), copy_size * sizeof(int32_t));
    return 1;
}

// Get AD (allelic depths) data - returns array of int32_t values
// Output: ad_data should be pre-allocated with size = sample_count * (n_alleles)
// Returns number of alleles on success, 0 on failure
size_t sav_variant_get_ad(const SavReaderHandle* handle, int32_t* ad_data, size_t max_size) {
    if (!handle || !ad_data) return 0;

    std::vector<int32_t> ad;
    if (!handle->current_variant.get_format("AD", ad)) {
        return 0;
    }

    size_t copy_size = std::min(ad.size(), max_size);
    std::memcpy(ad_data, ad.data(), copy_size * sizeof(int32_t));

    size_t sample_count = handle->sample_names.size();
    return sample_count > 0 ? ad.size() / sample_count : 0;
}

// Get number of filters
size_t sav_variant_filter_count(const SavReaderHandle* handle) {
    if (!handle) return 0;
    return handle->current_variant.filters().size();
}

// Get filter by index
const char* sav_variant_filter(const SavReaderHandle* handle, size_t idx) {
    if (!handle || idx >= handle->current_variant.filters().size()) return nullptr;
    return handle->current_variant.filters()[idx].c_str();
}

// Get INFO field as string
int sav_variant_get_info_string(const SavReaderHandle* handle, const char* key, char* buf, size_t buf_size) {
    if (!handle || !buf || buf_size == 0) return 0;

    std::string val;
    if (!handle->current_variant.get_info(key, val)) {
        return 0;
    }

    size_t copy_len = std::min(val.size(), buf_size - 1);
    std::memcpy(buf, val.c_str(), copy_len);
    buf[copy_len] = '\0';
    return 1;
}

// Get INFO field as int
int sav_variant_get_info_int(const SavReaderHandle* handle, const char* key, int32_t* value) {
    if (!handle || !value) return 0;
    return handle->current_variant.get_info(key, *value) ? 1 : 0;
}

// Get INFO field as float
int sav_variant_get_info_float(const SavReaderHandle* handle, const char* key, float* value) {
    if (!handle || !value) return 0;
    return handle->current_variant.get_info(key, *value) ? 1 : 0;
}

} // extern "C"
