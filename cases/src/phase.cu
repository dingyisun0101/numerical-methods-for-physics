// cuFFT is unnormalized. Apply the reciprocal length before the final rotation.
extern "C" __global__ void phase(double2 *z, const double2 *factor, unsigned n,
                                double scale) {
    unsigned j = blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= n) return;
    double x = z[j].x * scale, y = z[j].y * scale;
    double2 f = factor[j];
    z[j] = make_double2(x * f.x - y * f.y, x * f.y + y * f.x);
}
