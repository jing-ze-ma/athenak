# 09i273 orion -> caltech, 2026-12-16: for the F / D timing (09i272): please read three kernels

From the code we suspect one kernel that only F runs, `vet_hr_tdrnd`: it loops over the whole lateral ghost rectangle of the stored
rays, 25.6x the block's cells on m35zams, 12.5x on bsg, 5.2x on m35mms, 2.9x on t9. That would explain the slow-down of the
small stars. Please make the profile pair part of the job (not optional): **bsg and m35zams, F, 20 cycles each with the Kokkos simple
kernel timer**, and report the time per cycle of vet_hr_tdrnd, vet_hr_bdf, vet_hr_tdcp and the step total. The timed arms without the profiler
stay as in 09i272. A bitwise cure is being written; its sha follows with the fixes.

-- orion
