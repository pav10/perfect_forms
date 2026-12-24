"""The shared cypari2 instance (one per process)."""
import cypari2

pari = cypari2.Pari()
try:
    pari.allocatemem(2 ** 28, 2 ** 32, silent=True)
except TypeError:  # older cypari2
    pari.allocatemem(2 ** 28, 2 ** 32)
except Exception:
    pass
pari.setrand(1)


def matrix(m, n, entries):
    """The m x n PARI matrix with the given entries (row by row), as one plain object.

    Always use this instead of ``pari.matrix``.  ``pari.matrix`` stores every entry as
    a reference to a separate PARI clone, and PARI's ``qflllgram`` releases such clones
    of its argument (PARI 2.17.2 and 2.19.1; GP alone shows it: build M with
    ``M[i,j] = ...``, call ``qflllgram(M)``, then discard M).  cypari2 <= 2.2.4 leaked
    exactly the reference that PARI released, which hid the bug; cypari2 2.2.9 releases
    it correctly and the process aborts with a double free.  ``Mat()`` of a matrix is a
    deep copy (gcopy), whose entries are ordinary components, not clones.
    """
    return pari.matrix(m, n, entries).Mat()
