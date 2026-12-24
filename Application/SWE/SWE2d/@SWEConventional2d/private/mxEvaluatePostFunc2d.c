#include "mex.h"
#include "mxSWE2d.h"
#include <math.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#define NRHS 6
#define NLHS 1
#define NVAR 3

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[]) {
  /* check input & output */
  if (nrhs != NRHS) {
    mexPrintf("Matlab:%s:InvalidNumberInput,\n", __FILE__);
    mexPrintf("%d inputs required.\n", NRHS);
  }

  if (nlhs != NLHS) {
    mexPrintf("Matlab:%s:InvalidNumberOutput,\n", __FILE__);
    mexPrintf("%d inputs required.\n", NLHS);
  }

  /* get inputs */
  double hcrit = mxGetScalar(prhs[0]);
  double gra = mxGetScalar(prhs[1]);
  double* fphys = mxGetPr(prhs[2]);
  double* hc = mxGetPr(prhs[3]);
  double* qxc = mxGetPr(prhs[4]);
  double* qyc = mxGetPr(prhs[5]);

  /* get dimensions */
  const mwSize* dims = mxGetDimensions(prhs[2]);
  const size_t Np = dims[0];
  const size_t K = dims[1];

  const size_t ndimOut = 3;
  const mwSize dimOut[3] = {Np, K, NVAR};
  plhs[0] = mxCreateNumericArray(ndimOut, dimOut, mxDOUBLE_CLASS, mxREAL);

  double* h = fphys;
  double* qx = fphys + K * Np;
  double* qy = fphys + 2 * K * Np;

  double* h_pos = mxGetPr(plhs[0]);
  double* qx_pos = h_pos + K * Np;
  double* qy_pos = h_pos + 2 * K * Np;

  const double ksi = 0.0;
  // cell area and scalar averages
#ifdef _OPENMP
#pragma omp parallel for num_threads(DG_THREADS)
#endif
  for (int k = 0; k < K; k++) {
    double hmean = hc[k];
    double qxmean = qxc[k];
    double qymean = qyc[k];

    if (hmean <= ksi) {
      for (int n = 0; n < Np; n++) {
        size_t sk = k * Np + n;
        h[sk] = 0;
        qx[sk] = 0;
        qy[sk] = 0;
      }
      continue;
    }

    double hmin = h[k * Np];
    for (int n = 0; n < Np; n++) {
      hmin = min(hmin, h[k * Np + n]);
    }

    double theta;
    if (hmin < hmean) {
      theta = min((hmean - ksi) / (hmean - hmin), 1.0);
    } else {
      theta = 0.0;
    }

    for (int n = 0; n < Np; n++) {
      size_t sk = k * Np + n;
      h_pos[sk] = theta * (h[sk] - hmean) + hmean;
      qx_pos[sk] = theta * (qx[sk] - qxmean) + qxmean;
      qy_pos[sk] = theta * (qy[sk] - qymean) + qymean;
    }

    /* Cap the nodal velocity at the local characteristic speed
       umax = sqrt(2*gra*hmean) + |qmean|/hmean. The positivity
       scaling drives the minimal depth towards zero while the
       momentum keeps a finite value, so on dry-front nodes the
       velocity q/h blows up although the physical solution never
       exceeds the wave speed; capping those nodes removes the
       spurious velocity without touching the physical states. */
    const double umax =
        sqrt(2.0 * gra * hmean) + sqrt(qxmean * qxmean + qymean * qymean) /
                                      (hmean > hcrit ? hmean : hcrit);
    for (int n = 0; n < Np; n++) {
      size_t sk = k * Np + n;
      const double qn = sqrt(qx_pos[sk] * qx_pos[sk] + qy_pos[sk] * qy_pos[sk]);
      if (qn > umax * h_pos[sk]) { // cap the speed at umax
        const double w = (umax * h_pos[sk]) / qn;
        qx_pos[sk] *= w;
        qy_pos[sk] *= w;
      }
    }

    for (int n = 0; n < Np; n++) {
      size_t sk = k * Np + n;
      if (h_pos[sk] < hcrit) {  // dry nodes
        if (h_pos[sk] < 0.0) { // clean floating-point negative depths
          h_pos[sk] = 0.0;
        }
        qx_pos[sk] = 0.0;
        qy_pos[sk] = 0.0;
      }
    }
  }
  return;
}