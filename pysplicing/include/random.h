#ifndef PYSPLICING_RANDOM
#define PYSPLICING_RANDOM

#include <Python.h>
#include <stdint.h>

/* Native CPython-compatible Mersenne Twister used by the sampler (pyrandom.c). */
void pysplicing_init_rng(PyObject *splicing_module);
PyObject *pysplicing_seed(PyObject *self, PyObject *args);
PyObject *pysplicing_random(PyObject *self, PyObject *args);
PyObject *pysplicing_gauss(PyObject *self, PyObject *args);

#endif
