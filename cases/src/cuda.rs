//! Resident implementations for the periodic pulse batch and split wave packet.
//! Both offer the entire ordered program. A missing library leaves the host
//! implementation eligible, while any failure after launch invalidates the run.
use crate::common::Complex;
use cudarc::{
    cufft::{
        CudaFft, FftDirection,
        sys::{cufftType::CUFFT_Z2Z, double2},
    },
    driver::{CudaContext, CudaFunction, CudaSlice, CudaStream, LaunchConfig, PushKernelArg},
    nvrtc::{CompileOptions, compile_ptx_with_opts},
};
use staged_math::compute::{DeviceBindings, DeviceBlock, Error, Field, Program, Result};
use std::sync::Arc;

fn provider(e: impl std::fmt::Display) -> Error {
    Error::Provider(e.to_string())
}

/// Compile only after the planner selects CUDA. Keep the same arithmetic order
/// as the f64 host update, including the rounding between kick and drift.
fn kernel(source: &str, name: &str) -> Result<CudaFunction> {
    let ctx = CudaContext::new(0).map_err(provider)?;
    let (major, minor) = ctx.compute_capability().map_err(provider)?;
    let ptx = compile_ptx_with_opts(
        source,
        CompileOptions {
            fmad: Some(false),
            prec_div: Some(true),
            ftz: Some(false),
            options: vec![format!("--gpu-architecture=compute_{major}{minor}")],
            ..Default::default()
        },
    )
    .map_err(provider)?;
    ctx.load_module(ptx)
        .and_then(|module| module.load_function(name))
        .map_err(provider)
}

/// Probe the same runtime libraries that cudarc uses for this provider.
fn available(fft: bool) -> bool {
    // SAFETY: These probes only open the installed NVIDIA libraries.
    unsafe {
        cudarc::driver::sys::is_culib_present()
            && cudarc::nvrtc::sys::is_culib_present()
            && (!fft || cudarc::cufft::sys::is_culib_present())
    }
}

struct Ring {
    stream: Arc<CudaStream>,
    step: CudaFunction,
    state: CudaSlice<f64>,
    scratch: CudaSlice<f64>,
    size: u32,
    columns: u32,
    h: f64,
}
impl DeviceBlock for Ring {
    fn advance(&mut self, steps: u64) -> Result<()> {
        for _ in 0..steps {
            let mut call = self.stream.launch_builder(&self.step);
            call.arg(&self.state)
                .arg(&mut self.scratch)
                .arg(&self.size)
                .arg(&self.columns)
                .arg(&self.h);
            // SAFETY: both disjoint allocations have two size-element planes.
            // The grid and the checked unsigned parameters match the kernel ABI.
            unsafe { call.launch(LaunchConfig::for_num_elems(self.size)) }.map_err(provider)?;
            std::mem::swap(&mut self.state, &mut self.scratch);
        }
        self.stream.synchronize().map_err(provider)
    }
}

pub(crate) fn periodic(
    program: Program,
    field: &Field<f64>,
    n: usize,
    columns: usize,
    h: f64,
) -> Result<Program> {
    if !available(false) {
        return Ok(program);
    }
    let count = n.checked_mul(columns).ok_or(Error::SizeOverflow)?;
    let size = u32::try_from(count).map_err(provider)?;
    if size > u32::MAX / 2 || columns == 0 || columns > count {
        return Err(Error::SizeOverflow);
    }
    let mut bindings = DeviceBindings::<Ring>::new("cuda-periodic-euler", count, count * 32);
    let state = bindings.state(field, [2, n, columns], |b| {
        b.stream.clone_dtoh(&b.state).map_err(provider)
    })?;
    program.with_device_block(
        bindings,
        || kernel(include_str!("ring.cu"), "ring"),
        move |step, inputs| {
            let stream = CudaContext::new(0).map_err(provider)?.default_stream();
            let state = stream.clone_htod(inputs.get(&state)?).map_err(provider)?;
            let scratch = stream.alloc_zeros::<f64>(2 * count).map_err(provider)?;
            Ok(Ring {
                stream,
                step: step.clone(),
                state,
                scratch,
                size,
                columns: columns as u32,
                h,
            })
        },
    )
}

struct Packet {
    stream: Arc<CudaStream>,
    rotate: CudaFunction,
    fft: CudaFft,
    psi: CudaSlice<double2>,
    spectrum: CudaSlice<double2>,
    half: CudaSlice<double2>,
    kinetic: CudaSlice<double2>,
    n: u32,
}
impl Packet {
    fn phase(
        stream: &Arc<CudaStream>,
        rotate: &CudaFunction,
        n: u32,
        z: &mut CudaSlice<double2>,
        factor: &CudaSlice<double2>,
        scale: f64,
    ) -> Result<()> {
        let mut call = stream.launch_builder(rotate);
        call.arg(z).arg(factor).arg(&n).arg(&scale);
        // SAFETY: z and factor are distinct n-element arrays of the CUDA
        // double2 ABI. Each in-bounds thread owns one complex output.
        unsafe { call.launch(LaunchConfig::for_num_elems(n)) }.map_err(provider)?;
        Ok(())
    }
}
impl DeviceBlock for Packet {
    fn advance(&mut self, steps: u64) -> Result<()> {
        for _ in 0..steps {
            Self::phase(
                &self.stream,
                &self.rotate,
                self.n,
                &mut self.psi,
                &self.half,
                1.,
            )?;
            self.fft
                .exec_z2z(&mut self.psi, &mut self.spectrum, FftDirection::Forward)
                .map_err(provider)?;
            Self::phase(
                &self.stream,
                &self.rotate,
                self.n,
                &mut self.spectrum,
                &self.kinetic,
                1.,
            )?;
            self.fft
                .exec_z2z(&mut self.spectrum, &mut self.psi, FftDirection::Inverse)
                .map_err(provider)?;
            Self::phase(
                &self.stream,
                &self.rotate,
                self.n,
                &mut self.psi,
                &self.half,
                1. / self.n as f64,
            )?;
        }
        self.stream.synchronize().map_err(provider)
    }
}
pub(crate) fn wave_packet(
    program: Program,
    psi: &Field<Complex>,
    half: &Field<Complex>,
    kinetic: &Field<Complex>,
    n: usize,
) -> Result<Program> {
    if !available(true) {
        return Ok(program);
    }
    let len = i32::try_from(n).map_err(provider)?;
    // Four complex buffers plus cuFFT's worst-case eight complex work arrays.
    let mut bindings = DeviceBindings::<Packet>::new(
        "cuda-split-packet",
        n,
        n.checked_mul(12 * 16).ok_or(Error::SizeOverflow)?,
    );
    let state = bindings.state(psi, [n], |p| {
        Ok(p.stream
            .clone_dtoh(&p.psi)
            .map_err(provider)?
            .into_iter()
            .map(|z| Complex::new(z.x, z.y))
            .collect())
    })?;
    let half = bindings.input(half, [n])?;
    let kinetic = bindings.input(kinetic, [n])?;
    program.with_device_block(
        bindings,
        || kernel(include_str!("phase.cu"), "phase"),
        move |rotate, inputs| {
            let stream = CudaContext::new(0).map_err(provider)?.default_stream();
            let fft = CudaFft::plan_1d(len, CUFFT_Z2Z, 1, stream.clone()).map_err(provider)?;
            let upload = |v: &[Complex]| {
                stream
                    .clone_htod(
                        &v.iter()
                            .map(|z| double2 { x: z.re, y: z.im })
                            .collect::<Vec<_>>(),
                    )
                    .map_err(provider)
            };
            Ok(Packet {
                psi: upload(inputs.get(&state)?)?,
                half: upload(inputs.get(&half)?)?,
                kinetic: upload(inputs.get(&kinetic)?)?,
                spectrum: stream.alloc_zeros(n).map_err(provider)?,
                stream,
                fft,
                rotate: rotate.clone(),
                n: n as u32,
            })
        },
    )
}
