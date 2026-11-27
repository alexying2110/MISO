"""Read and write pickled objects (used for indexed GFF files)."""
import os
import pickle


def load_pickled_file(pickled_filename):
    """Load a pickle; returns None if the file does not exist.

    Indexes written by the original Python 2 MISO are also readable: their
    byte strings are decoded as latin-1.
    """
    if not os.access(pickled_filename, os.F_OK):
        return None
    with open(pickled_filename, "rb") as pickled_file:
        try:
            return pickle.load(pickled_file)
        except UnicodeDecodeError:
            pickled_file.seek(0)
            return pickle.load(pickled_file, encoding="latin1")


def write_pickled_file(obj_to_pickle, pickled_filename):
    with open(pickled_filename, "wb") as pickled_file:
        pickle.dump(obj_to_pickle, pickled_file, -1)
