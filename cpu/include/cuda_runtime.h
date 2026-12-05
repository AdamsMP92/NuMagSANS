#pragma once

#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <new>
#include <unordered_map>
#include <utility>

#define __global__

namespace numagsans_cpu {

struct Dimension {
    unsigned int x;
};

struct Allocation {
    std::unique_ptr<void, decltype(&std::free)> buffer;
    std::size_t bytes;
};

inline std::unordered_map<void*, Allocation> allocations;
inline std::size_t allocated_bytes = 0;

} // namespace numagsans_cpu

inline numagsans_cpu::Dimension blockIdx{}, blockDim{}, threadIdx{};

namespace numagsans_cpu {

template <typename Kernel, typename... Args>
void launch(Kernel kernel, unsigned int blocks, unsigned int threads, Args... args) {
    blockDim.x = threads;
    for (blockIdx.x = 0; blockIdx.x < blocks; ++blockIdx.x) {
        for (threadIdx.x = 0; threadIdx.x < threads; ++threadIdx.x) {
            kernel(args...);
        }
    }
}

} // namespace numagsans_cpu

enum cudaError_t { cudaSuccess };
enum cudaMemcpyKind { cudaMemcpyHostToDevice, cudaMemcpyDeviceToHost };

template <typename T>
cudaError_t cudaMalloc(T** result, std::size_t bytes) {
    if (bytes == 0) {
        *result = nullptr;
        return cudaSuccess;
    }

    std::unique_ptr<void, decltype(&std::free)> buffer(std::malloc(bytes), &std::free);
    if (!buffer) {
        throw std::bad_alloc();
    }
    void* pointer = buffer.get();
    numagsans_cpu::allocations.emplace(pointer, numagsans_cpu::Allocation{std::move(buffer), bytes});
    numagsans_cpu::allocated_bytes += bytes;
    *result = static_cast<T*>(pointer);
    return cudaSuccess;
}

inline cudaError_t cudaMemcpy(void* destination, const void* source, std::size_t bytes, cudaMemcpyKind) {
    if (bytes != 0) {
        std::memcpy(destination, source, bytes);
    }
    return cudaSuccess;
}

inline cudaError_t cudaMemset(void* destination, int value, std::size_t bytes) {
    if (bytes != 0) {
        std::memset(destination, value, bytes);
    }
    return cudaSuccess;
}

inline cudaError_t cudaFree(void* pointer) {
    if (pointer != nullptr) {
        numagsans_cpu::allocated_bytes -= numagsans_cpu::allocations.at(pointer).bytes;
        numagsans_cpu::allocations.erase(pointer);
    }
    return cudaSuccess;
}

inline cudaError_t cudaMemGetInfo(std::size_t* free_bytes, std::size_t* total_bytes) {
    *free_bytes = 0;
    *total_bytes = numagsans_cpu::allocated_bytes;
    return cudaSuccess;
}

inline cudaError_t cudaGetLastError() { return cudaSuccess; }
inline cudaError_t cudaDeviceSynchronize() { return cudaSuccess; }
inline const char* cudaGetErrorString(cudaError_t) { return "success"; }
