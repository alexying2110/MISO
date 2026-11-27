/*
 * Random numbers for the MISO sampler.
 *
 * Upstream pysplicing called back into Python's `random` module for every
 * random number (random.random / random.gauss / random.randint).  That costs a
 * Python call per draw and ties the sampler to the interpreter.  This file
 * replaces the callbacks with a native replica of CPython's generator:
 *
 *   - MT19937 with CPython's `init_by_array` seeding (random.seed(int)),
 *   - random()  == CPython random_random (53-bit, two 32-bit draws),
 *   - gauss()   == Lib/random.py Random.gauss (Box-Muller pair, cached second
 *                  value in gauss_next).
 *
 * Seeded with the same integer, the stream is bit-for-bit the stream that
 * upstream MISO consumed through Python's `random` module, so sampler output
 * stays byte-identical to the original (given the same seed).
 *
 * Python API (registered in pysplicing.c):
 *   pysplicing.seed(key)   key: tuple of uint32 words of abs(seed), least
 *                          significant first (what random.seed(int) uses).
 *   pysplicing.random()    next uniform [0, 1) double (for tests).
 */
#include <math.h>
#include <limits.h>

#include "random.h"
#include "splicing_random.h"
#include "splicing_error.h"

#define MT_N 624
#define MT_M 397
#define MT_MATRIX_A 0x9908b0dfU
#define MT_UPPER_MASK 0x80000000U
#define MT_LOWER_MASK 0x7fffffffU

typedef struct {
  uint32_t state[MT_N];
  int index;
  int has_gauss_next;
  double gauss_next;
} pysplicing_mt_t;

static pysplicing_mt_t mt_state;

/* --- CPython _randommodule.c, transcribed ------------------------------ */

static uint32_t mt_genrand_uint32(pysplicing_mt_t *self) {
  static const uint32_t mag01[2] = {0x0U, MT_MATRIX_A};
  uint32_t y;
  uint32_t *mt = self->state;

  if (self->index >= MT_N) {
    int kk;
    for (kk = 0; kk < MT_N - MT_M; kk++) {
      y = (mt[kk] & MT_UPPER_MASK) | (mt[kk + 1] & MT_LOWER_MASK);
      mt[kk] = mt[kk + MT_M] ^ (y >> 1) ^ mag01[y & 0x1U];
    }
    for (; kk < MT_N - 1; kk++) {
      y = (mt[kk] & MT_UPPER_MASK) | (mt[kk + 1] & MT_LOWER_MASK);
      mt[kk] = mt[kk + (MT_M - MT_N)] ^ (y >> 1) ^ mag01[y & 0x1U];
    }
    y = (mt[MT_N - 1] & MT_UPPER_MASK) | (mt[0] & MT_LOWER_MASK);
    mt[MT_N - 1] = mt[MT_M - 1] ^ (y >> 1) ^ mag01[y & 0x1U];
    self->index = 0;
  }

  y = mt[self->index++];
  y ^= (y >> 11);
  y ^= (y << 7) & 0x9d2c5680U;
  y ^= (y << 15) & 0xefc60000U;
  y ^= (y >> 18);
  return y;
}

static void mt_init_genrand(pysplicing_mt_t *self, uint32_t s) {
  int mti;
  uint32_t *mt = self->state;
  mt[0] = s;
  for (mti = 1; mti < MT_N; mti++) {
    mt[mti] = (1812433253U * (mt[mti - 1] ^ (mt[mti - 1] >> 30)) + mti);
  }
  self->index = mti;
}

static void mt_init_by_array(pysplicing_mt_t *self, const uint32_t *init_key,
                             size_t key_length) {
  size_t i, j, k;
  uint32_t *mt = self->state;
  mt_init_genrand(self, 19650218U);
  i = 1; j = 0;
  k = (MT_N > key_length ? MT_N : key_length);
  for (; k; k--) {
    mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1664525U))
            + init_key[j] + (uint32_t) j;
    i++; j++;
    if (i >= MT_N) { mt[0] = mt[MT_N - 1]; i = 1; }
    if (j >= key_length) j = 0;
  }
  for (k = MT_N - 1; k; k--) {
    mt[i] = (mt[i] ^ ((mt[i - 1] ^ (mt[i - 1] >> 30)) * 1566083941U))
            - (uint32_t) i;
    i++;
    if (i >= MT_N) { mt[0] = mt[MT_N - 1]; i = 1; }
  }
  mt[0] = 0x80000000U;  /* MSB is 1; assuring non-zero initial array */
}

/* random.random(): 53-bit precision float in [0, 1). */
static double mt_random(pysplicing_mt_t *self) {
  uint32_t a = mt_genrand_uint32(self) >> 5, b = mt_genrand_uint32(self) >> 6;
  return (a * 67108864.0 + b) * (1.0 / 9007199254740992.0);
}

/* random.gauss(0, 1) from Lib/random.py (same in Python 2.7 and 3.x). */
static double mt_gauss(pysplicing_mt_t *self) {
  double z;
  if (self->has_gauss_next) {
    z = self->gauss_next;
    self->has_gauss_next = 0;
  } else {
    double x2pi = mt_random(self) * (2.0 * M_PI);
    double g2rad = sqrt(-2.0 * log(1.0 - mt_random(self)));
    z = cos(x2pi) * g2rad;
    self->gauss_next = sin(x2pi) * g2rad;
    self->has_gauss_next = 1;
  }
  /* Python returns mu + z*sigma with mu=0.0, sigma=1.0: 0.0 + z*1.0. */
  return 0.0 + z * 1.0;
}

/* --- splicing RNG type --------------------------------------------------- */

static int pysplicing_rng_init(void **state) {
  *state = &mt_state;
  return 0;
}

static void pysplicing_rng_destroy(void *state) { (void) state; }

static int pysplicing_rng_seed(void *state, unsigned long int seed) {
  uint32_t key[2];
  size_t n = 1;
  key[0] = (uint32_t) (seed & 0xffffffffUL);
  key[1] = (uint32_t) ((unsigned long long) seed >> 32);
  if (key[1]) n = 2;
  mt_init_by_array((pysplicing_mt_t *) state, key, n);
  ((pysplicing_mt_t *) state)->has_gauss_next = 0;
  return 0;
}

/* Only used by the read simulators (RNG_INTEGER); not part of the
   CPython-compatible contract. 63 random bits. */
static unsigned long int pysplicing_rng_get(void *state) {
  pysplicing_mt_t *s = (pysplicing_mt_t *) state;
  unsigned long long hi = mt_genrand_uint32(s), lo = mt_genrand_uint32(s);
  return (unsigned long int) (((hi << 32) | lo) & (unsigned long long) LONG_MAX);
}

static double pysplicing_rng_get_real(void *state) {
  return mt_random((pysplicing_mt_t *) state);
}

static double pysplicing_rng_get_norm(void *state) {
  return mt_gauss((pysplicing_mt_t *) state);
}

static splicing_rng_type_t pysplicing_rngtype_mt = {
  /* name= */      "CPython-compatible MT19937",
  /* min=  */      0,
  /* max=  */      LONG_MAX,
  /* init= */      pysplicing_rng_init,
  /* destroy= */   pysplicing_rng_destroy,
  /* seed= */      pysplicing_rng_seed,
  /* get= */       pysplicing_rng_get,
  /* get_real */   pysplicing_rng_get_real,
  /* get_norm= */  pysplicing_rng_get_norm,
  /* get_geom= */  0,
  /* get_binom= */ 0,
  /* get_gamma= */ 0
};

static splicing_rng_t pysplicing_rng = {&pysplicing_rngtype_mt, &mt_state, 0};

/* --- Python API ------------------------------------------------------- */

PyObject *pysplicing_seed(PyObject *self, PyObject *args) {
  PyObject *key_tuple;
  Py_ssize_t i, n;
  uint32_t *key;
  (void) self;

  if (!PyArg_ParseTuple(args, "O!", &PyTuple_Type, &key_tuple)) {
    return NULL;
  }
  n = PyTuple_Size(key_tuple);
  if (n < 1) {
    PyErr_SetString(PyExc_ValueError, "seed key must have >= 1 word");
    return NULL;
  }
  key = PyMem_Malloc(sizeof(uint32_t) * (size_t) n);
  if (!key) { return PyErr_NoMemory(); }
  for (i = 0; i < n; i++) {
    unsigned long w = PyLong_AsUnsignedLong(PyTuple_GET_ITEM(key_tuple, i));
    if (PyErr_Occurred() || w > 0xffffffffUL) {
      PyMem_Free(key);
      if (!PyErr_Occurred()) {
        PyErr_SetString(PyExc_ValueError, "seed words must be uint32");
      }
      return NULL;
    }
    key[i] = (uint32_t) w;
  }
  mt_init_by_array(&mt_state, key, (size_t) n);
  mt_state.has_gauss_next = 0;
  PyMem_Free(key);
  Py_RETURN_NONE;
}

PyObject *pysplicing_random(PyObject *self, PyObject *args) {
  (void) self; (void) args;
  return PyFloat_FromDouble(mt_random(&mt_state));
}

PyObject *pysplicing_gauss(PyObject *self, PyObject *args) {
  (void) self; (void) args;
  return PyFloat_FromDouble(mt_gauss(&mt_state));
}

void pysplicing_init_rng(PyObject *splicing_module) {
  uint32_t key[1] = {5489U};
  (void) splicing_module;
  /* Deterministic default; callers seed per event via pysplicing.seed(). */
  mt_init_by_array(&mt_state, key, 1);
  mt_state.has_gauss_next = 0;
  splicing_rng_set_default(&pysplicing_rng);
}
