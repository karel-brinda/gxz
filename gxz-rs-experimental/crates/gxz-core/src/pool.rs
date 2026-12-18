// SPDX-License-Identifier: MIT
//
// Thread pool: fork-join over job indices (-T1 never creates threads).
// Port of pool_* of gxz_enc.c with std::thread, Mutex and Condvar.

use core::ffi::c_void;
use std::sync::{Condvar, Mutex};
use std::thread::JoinHandle;

pub type PoolFn = unsafe fn(arg: *mut c_void, job: usize, tid: u32);

struct State {
    func: Option<PoolFn>,
    arg: *mut c_void,
    njobs: usize,
    next: usize,
    running: usize,
    epoch: u64,
    stop: bool,
    // One background job at a time: a worker runs it alongside any
    // number of pool_run() calls (and takes no jobs of those meanwhile).
    bg_fn: Option<PoolFn>,
    bg_arg: *mut c_void,
    bg_pending: bool,
    bg_running: bool,
}

// The raw argument pointers are owned by the engine, which keeps them
// valid while jobs run (as in C).
unsafe impl Send for State {}

pub struct Pool {
    mu: Mutex<State>,
    cv_work: Condvar,
    cv_done: Condvar,
    threads: Vec<JoinHandle<()>>,
    /// Including the calling thread.
    pub nthreads: u32,
}

struct SendPtr(*const Pool);
unsafe impl Send for SendPtr {}

impl Pool {
    /// Called with the mutex held; returns it held.
    fn drain<'g>(
        &'g self,
        mut g: std::sync::MutexGuard<'g, State>,
        tid: u32,
    ) -> std::sync::MutexGuard<'g, State> {
        while g.next < g.njobs {
            let job = g.next;
            g.next += 1;
            g.running += 1;
            let f = g.func.unwrap();
            let arg = g.arg;
            drop(g);
            unsafe { f(arg, job, tid) };
            g = self.mu.lock().unwrap();
            g.running -= 1;
        }
        g
    }

    fn main(&self, tid: u32) {
        let mut seen = 0u64;
        let mut g = self.mu.lock().unwrap();
        loop {
            while !g.stop && g.epoch == seen && !g.bg_pending {
                g = self.cv_work.wait(g).unwrap();
            }
            if g.stop {
                break;
            }
            if g.bg_pending {
                g.bg_pending = false;
                g.bg_running = true;
                let f = g.bg_fn.unwrap();
                let arg = g.bg_arg;
                drop(g);
                unsafe { f(arg, 0, tid) };
                g = self.mu.lock().unwrap();
                g.bg_running = false;
                self.cv_done.notify_all();
                continue;
            }
            seen = g.epoch;
            g = self.drain(g, tid);
            if g.running == 0 {
                self.cv_done.notify_one();
            }
        }
        drop(g);
    }
}

/// pool_create: nthreads including the caller (threads are created only
/// for nthreads > 1). The pool is boxed so that workers can refer to it.
pub fn pool_create(nthreads: u32) -> Box<Pool> {
    let mut pl = Box::new(Pool {
        mu: Mutex::new(State {
            func: None,
            arg: core::ptr::null_mut(),
            njobs: 0,
            next: 0,
            running: 0,
            epoch: 0,
            stop: false,
            bg_fn: None,
            bg_arg: core::ptr::null_mut(),
            bg_pending: false,
            bg_running: false,
        }),
        cv_work: Condvar::new(),
        cv_done: Condvar::new(),
        threads: Vec::new(),
        nthreads,
    });
    if nthreads > 1 {
        let p: *const Pool = &*pl;
        let mut hs = Vec::with_capacity(nthreads as usize - 1);
        for i in 0..nthreads - 1 {
            let sp = SendPtr(p);
            let h = std::thread::Builder::new()
                .spawn(move || {
                    let sp = sp;
                    // The pool outlives its threads (pool_destroy joins).
                    unsafe { (*sp.0).main(i + 1) }
                })
                .unwrap_or_else(|_| gxz_api::die!("cannot create thread"));
            hs.push(h);
        }
        pl.threads = hs;
    }
    pl
}

/// Run fn(arg, job, tid) for job = 0..njobs-1 on the pool, including the
/// calling thread (tid 0); returns when all jobs are done.
pub unsafe fn pool_run(pl: Option<&Pool>, f: PoolFn, arg: *mut c_void, njobs: usize) {
    let pl = match pl {
        Some(p) if p.nthreads != 1 && njobs > 1 => p,
        _ => {
            for j in 0..njobs {
                f(arg, j, 0);
            }
            return;
        }
    };
    let mut g = pl.mu.lock().unwrap();
    g.func = Some(f);
    g.arg = arg;
    g.njobs = njobs;
    g.next = 0;
    g.epoch += 1;
    pl.cv_work.notify_all();
    g = pl.drain(g, 0);
    while g.running != 0 {
        g = pl.cv_done.wait(g).unwrap();
    }
    g.njobs = 0;
    drop(g);
}

/// Start fn(arg, 0, tid) on one worker thread and return at once; the pool
/// keeps serving pool_run() with its other threads. One background job at
/// a time; pool_bg_wait() returns when it has finished.
pub unsafe fn pool_bg_start(pl: &Pool, f: PoolFn, arg: *mut c_void) {
    let mut g = pl.mu.lock().unwrap();
    g.bg_fn = Some(f);
    g.bg_arg = arg;
    g.bg_pending = true;
    pl.cv_work.notify_all();
    drop(g);
}

pub fn pool_bg_wait(pl: &Pool) {
    let mut g = pl.mu.lock().unwrap();
    while g.bg_pending || g.bg_running {
        g = pl.cv_done.wait(g).unwrap();
    }
    drop(g);
}

/// pool_destroy
pub fn pool_destroy(pl: Option<Box<Pool>>) {
    let mut pl = match pl {
        Some(p) => p,
        None => return,
    };
    {
        let mut g = pl.mu.lock().unwrap();
        g.stop = true;
        pl.cv_work.notify_all();
        drop(g);
    }
    for h in pl.threads.drain(..) {
        let _ = h.join();
    }
}
