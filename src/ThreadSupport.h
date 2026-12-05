#ifndef SRC_THREADSUPPORT_H_
#define SRC_THREADSUPPORT_H_

#ifdef _OPENMP
#include <omp.h>
#endif

// Thin wrappers so the code also builds without OpenMP.
namespace ThreadSupport {

// Number of threads a parallel region would use at this point.
inline int maxThreads() {
#ifdef _OPENMP
    return omp_get_max_threads();
#else
    return 1;
#endif
}

// Index of the calling thread in its team, 0 outside a parallel region.
inline int threadId() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}

}  // namespace ThreadSupport

#endif  // SRC_THREADSUPPORT_H_
