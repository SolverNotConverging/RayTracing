#include "spectrum_cuda.hpp"
#include <cuda_runtime.h>
#include <algorithm>
#include <stdexcept>
#include <string>

namespace rt::detail {
namespace {
    void check(cudaError_t status) {
        if (status != cudaSuccess)
            throw std::runtime_error(std::string("CUDA spectrum: ") + cudaGetErrorString(status));
    }

    template<class T>
    struct Buffer {
        T *data = nullptr;
        explicit Buffer(std::size_t n) {
            if (n) check(cudaMalloc(&data,n*sizeof(T)));
        }
        Buffer(const Buffer &) = delete;
        Buffer &operator=(const Buffer &) = delete;
        ~Buffer() { if (data) cudaFree(data); }
    };

    __device__ double2 rotate(double2 x, double c, double s) {
        return make_double2(x.x*c-x.y*s, x.x*s+x.y*c);
    }

    // Larger frozen sums are compute bound. One block per tone exposes
    // parallelism along the path axis too, with a fixed reduction tree.
    __global__ void frozen(const double *delay, const double *f, const double2 *a,
                           double2 *out, std::size_t paths) {
        __shared__ double2 partial[128];
        const auto lane = threadIdx.x;
        const double hz = f[blockIdx.x];
        double2 sum{}, error{};
        for (std::size_t j=lane; j<paths; j+=blockDim.x) {
            double s,c;
            sincos(6.2831853071795864769*remainder(delay[j]*hz,1.),&s,&c);
            const double2 v = rotate(a[j],c,s);
            const double2 y{v.x-error.x,v.y-error.y};
            const double2 next{sum.x+y.x,sum.y+y.y};
            error = {(next.x-sum.x)-y.x,(next.y-sum.y)-y.y};
            sum = next;
        }
        partial[lane] = sum;
        for (unsigned width=64; width; width>>=1) {
            __syncthreads();
            if (lane < width) {
                partial[lane].x += partial[lane+width].x;
                partial[lane].y += partial[lane+width].y;
            }
        }
        if (lane==0) out[blockIdx.x] = partial[0];
    }

    // Adjacent lanes read consecutive frequencies. Each lane accumulates in
    // path order, so the result is independent of scheduling and tile shape.
    __global__ void synthesize(const double *delay, const double *f, double2 *amplitude,
                               double2 *field, double2 *out, std::size_t paths, std::size_t tones) {
        const std::size_t i = blockIdx.x*blockDim.x+threadIdx.x;
        if (i >= tones) return;
        double2 sum{}, error{};
        for (std::size_t j=0; j<paths; ++j) {
            double s,c;
            sincos(6.2831853071795864769*remainder(delay[j]*f[i],1.),&s,&c);
            const auto idx = field ? j*tones+i : j;
            const double2 value = rotate(amplitude[idx],c,s);
            if (field) {
                amplitude[idx] = value;
                for (int k=0; k<3; ++k) field[3*idx+k] = rotate(field[3*idx+k],c,s);
            }
            const double2 y{value.x-error.x, value.y-error.y};
            const double2 next{sum.x+y.x,sum.y+y.y};
            error = {(next.x-sum.x)-y.x,(next.y-sum.y)-y.y};
            sum = next;
        }
        out[i] = sum;
    }
}

bool device_available() {
    int devices = 0;
    return cudaGetDeviceCount(&devices) == cudaSuccess && devices > 0;
}

void cuda_synthesize(const std::vector<double> &delays, const std::vector<double> &frequencies,
                     std::vector<std::complex<double>> &amplitudes, std::vector<std::complex<double>> *fields,
                     std::vector<std::complex<double>> &values) {
    static_assert(sizeof(double2) == sizeof(std::complex<double>));
    const std::size_t np = delays.size(), nf = frequencies.size();
    const std::size_t maxBytes = 128ull*1024*1024;
    const std::size_t width = std::min(nf,std::max<std::size_t>(1,maxBytes/(24+(fields ? np*64 : 0))));
    Buffer<double> d(np), freq(width);
    Buffer<double2> a(fields ? np*width : np), e(fields ? 3*np*width : 0), result(width);
    check(cudaMemcpy(d.data,delays.data(),np*sizeof(double),cudaMemcpyHostToDevice));
    if (!fields) check(cudaMemcpy(a.data,amplitudes.data(),np*sizeof(double2),cudaMemcpyHostToDevice));
    for (std::size_t start=0; start<nf; start+=width) {
        const auto count = std::min(width,nf-start);
        check(cudaMemcpy(freq.data,frequencies.data()+start,count*sizeof(double),cudaMemcpyHostToDevice));
        auto copy = [&](double2 *gpu, std::complex<double> *host, std::size_t components, bool upload) {
            const auto stride = components*sizeof(double2);
            host += start*components;
            if (upload) check(cudaMemcpy2D(gpu,count*stride,host,nf*stride,count*stride,np,cudaMemcpyHostToDevice));
            else check(cudaMemcpy2D(host,nf*stride,gpu,count*stride,count*stride,np,cudaMemcpyDeviceToHost));
        };
        if (fields) {
            copy(a.data,amplitudes.data(),1,true);
            copy(e.data,fields->data(),3,true);
        }
        if (!fields && np>=128)
            frozen<<<static_cast<unsigned>(count),128>>>(d.data,freq.data,a.data,result.data,np);
        else
            synthesize<<<static_cast<unsigned>((count+127)/128),128>>>(d.data,freq.data,a.data,e.data,
                                                                         result.data,np,count);
        check(cudaGetLastError());
        check(cudaMemcpy(values.data()+start,result.data,count*sizeof(double2),cudaMemcpyDeviceToHost));
        if (fields) {
            copy(a.data,amplitudes.data(),1,false);
            copy(e.data,fields->data(),3,false);
        }
    }
}
} // namespace rt::detail
