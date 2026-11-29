// The extension module meshsearch_consumer, which determinism.cmake adds to
// the build of the scikit-build-core consumer, examples/downstream/python.
// Written against the CPython C API, so that it needs nothing from the
// consumer's binding library: hashes() returns the determinism cases computed
// with the meshsearch the build found, as a dict of key to SHA-256 hex
// digest, and meshsearch_version is MESHSEARCH_VERSION.

#define PY_SSIZE_T_CLEAN
#include <Python.h>

#include "../common/determinism.h"

#include <meshsearch/MeshGrid.h>
#include <meshsearch/Version.h>

#include <exception>

namespace {

  PyObject* hashes (PyObject*, PyObject*)
  {
    try {
      PyObject* out = PyDict_New();
      if (out == nullptr) return nullptr;
      for (const auto& [key, digest] : consumer::computeHashes()) {
        PyObject* value = PyUnicode_FromString(digest.c_str());
        if (value == nullptr || PyDict_SetItemString(out, key.c_str(), value) != 0) {
          Py_XDECREF(value);
          Py_DECREF(out);
          return nullptr;
        }
        Py_DECREF(value);
      }
      return out;
    }
    catch (const meshsearch::Error& e) {
      PyErr_SetString(PyExc_ValueError, e.what());
    }
    catch (const std::exception& e) {
      PyErr_SetString(PyExc_RuntimeError, e.what());
    }
    return nullptr;
  }

  PyMethodDef methods[] = {
    {"hashes", hashes, METH_NOARGS, "The determinism cases, key to SHA-256 hex digest."},
    {nullptr, nullptr, 0, nullptr}};

  PyModuleDef module = {PyModuleDef_HEAD_INIT, "meshsearch_consumer",
                        "Runs meshsearch's determinism cases from C++.", -1, methods,
                        nullptr, nullptr, nullptr, nullptr};

}

PyMODINIT_FUNC PyInit_meshsearch_consumer ()
{
  PyObject* m = PyModule_Create(&module);
  if (m != nullptr && PyModule_AddStringConstant(m, "meshsearch_version", MESHSEARCH_VERSION) != 0) {
    Py_DECREF(m);
    return nullptr;
  }
  return m;
}
