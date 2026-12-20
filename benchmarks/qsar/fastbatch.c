/* Multi-threaded batch driver around the cchem C API, used by readme_benchmark.py.
 * One pthread per slice of the input; each row is the requested descriptors followed,
 * optionally, by folded Rogers-Hahn Morgan (2048), 2D autocorrelation (310), and
 * pharmacophore (1024) fingerprint features. */
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include "cchem/cchem.h"
#include "cchem/utils/descriptors.h"

#define FASTBATCH_FP_WIDTH (2048 + CCHEM_AUTOCORR2D_FP_SIZE + 1024)

typedef struct {
    const char* const* smiles;
    size_t n_mols;
    const descriptor_def_t* const* defs;
    int n_desc;
    int include_fp; // 0 = desc only, 1 = desc + 2048 morgan + 310 autocorr2d + 1024 pharm
    double* out_mat;
    size_t stride;
    size_t start;
    size_t end;
} worker_arg_t;

static void* worker_fn(void* p) {
    worker_arg_t* arg = (worker_arg_t*)p;
    descriptor_value_t* vals = NULL;
    if (arg->n_desc > 0) {
        vals = (descriptor_value_t*)malloc((size_t)arg->n_desc * sizeof(descriptor_value_t));
    }
    uint64_t fp_buf[4096];
    float ac_buf[CCHEM_AUTOCORR2D_FP_SIZE];
    for (size_t i = arg->start; i < arg->end; i++) {
        double* row = arg->out_mat + i * arg->stride;
        for (size_t c = 0; c < (size_t)arg->n_desc; c++) row[c] = NAN;
        if (arg->include_fp) {
            memset(row + arg->n_desc, 0, FASTBATCH_FP_WIDTH * sizeof(double));
        }
        char err[256] = {0};
        molecule_t* mol = smiles_to_molecule(arg->smiles[i], err, sizeof(err));
        if (!mol) continue;
        if (arg->n_desc > 0) {
            if (descriptors_compute_resolved(mol, arg->defs, arg->n_desc, vals) == CCHEM_OK) {
                for (int j = 0; j < arg->n_desc; j++) {
                    row[j] = (arg->defs[j]->value_type == DESC_VALUE_INT)
                                 ? (double)vals[j].i
                                 : vals[j].d;
                }
            }
        }
        if (arg->include_fp) {
            double* mfp = row + arg->n_desc;
            double* afp = mfp + 2048;
            double* pfp = afp + CCHEM_AUTOCORR2D_FP_SIZE;
            int nm = molecule_morgan_fingerprint(mol, 2, fp_buf, 4096);
            if (nm > 0) {
                int cap = nm < 4096 ? nm : 4096;
                for (int k = 0; k < cap; k++) mfp[fp_buf[k] & 2047u] += 1.0;
            }
            if (molecule_autocorr2d_fingerprint(mol, ac_buf, CCHEM_AUTOCORR2D_FP_SIZE) == CCHEM_AUTOCORR2D_FP_SIZE) {
                for (int k = 0; k < CCHEM_AUTOCORR2D_FP_SIZE; k++) afp[k] = (double)ac_buf[k];
            }
            int np = molecule_pharmacophore_fingerprint(mol, 2, fp_buf, 4096);
            if (np > 0) {
                int cap = np < 4096 ? np : 4096;
                for (int k = 0; k < cap; k++) pfp[fp_buf[k] & 1023u] += 1.0;
            }
        }
        molecule_free(mol);
    }
    free(vals);
    return NULL;
}

int cchem_fast_init(void) {
    descriptors_init();
    return descriptor_count();
}

int cchem_fast_featurize(
    const char* const* smiles,
    size_t n_mols,
    const char* const* desc_names,
    int n_desc,
    int include_fp,
    int n_threads,
    double* out_mat
) {
    if (n_threads < 1) n_threads = 1;
    if (n_threads > 64) n_threads = 64;
    const descriptor_def_t** defs = (const descriptor_def_t**)malloc((size_t)n_desc * sizeof(void*));
    for (int j = 0; j < n_desc; j++) {
        defs[j] = descriptor_get(desc_names[j]);
        if (!defs[j]) { free(defs); return -(j + 1); }
    }
    size_t stride = (size_t)n_desc + (include_fp ? (size_t)FASTBATCH_FP_WIDTH : 0);
    if (n_threads == 1 || n_mols < 16) {
        worker_arg_t a = {smiles, n_mols, defs, n_desc, include_fp, out_mat, stride, 0, n_mols};
        worker_fn(&a);
    } else {
        pthread_t threads[64];
        worker_arg_t args[64];
        size_t chunk = (n_mols + (size_t)n_threads - 1) / (size_t)n_threads;
        int launched = 0;
        for (int t = 0; t < n_threads; t++) {
            size_t s = (size_t)t * chunk;
            if (s >= n_mols) break;
            size_t e = s + chunk;
            if (e > n_mols) e = n_mols;
            args[t] = (worker_arg_t){smiles, n_mols, defs, n_desc, include_fp, out_mat, stride, s, e};
            pthread_create(&threads[t], NULL, worker_fn, &args[t]);
            launched++;
        }
        for (int t = 0; t < launched; t++) pthread_join(threads[t], NULL);
    }
    free(defs);
    return 0;
}
