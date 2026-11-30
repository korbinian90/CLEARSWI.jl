data_path = CLEARSWI.dir("test", "data", "small")
TEs = [4, 8, 12]
mag_nii = readmag("$data_path/Mag.nii")
hdr = mag_nii.header
phase_nii = readphase("$data_path/Phase.nii")
data = Data(mag_nii, phase_nii, hdr, TEs)

@test Options().phase_unwrap_kernel == :dct
@test Options(phase_unwrap_kernel=:fft).phase_unwrap_kernel == :fft

swi_dct = calculateSWI(data, Options(phase_unwrap=:laplacian, phase_unwrap_kernel=:dct))
swi_fft = calculateSWI(data, Options(phase_unwrap=:laplacian, phase_unwrap_kernel=:fft))
@test size(swi_dct) == size(swi_fft)
@test all(isfinite, swi_dct)
@test all(isfinite, swi_fft)
@test swi_dct != swi_fft

swi_slice_fft = calculateSWI(data, Options(phase_unwrap=:laplacianslice, phase_unwrap_kernel=:fft))
@test all(isfinite, swi_slice_fft)

@test_throws ErrorException calculateSWI(data, Options(phase_unwrap=:laplacian, phase_unwrap_kernel=:wavelet))
