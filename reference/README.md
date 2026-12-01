# Historical computational kernels

Selected C source files from the original numerical study are preserved here for comparison with the Python edition. They are source excerpts, not standalone build targets. The executable interface for this edition is the Python package.

The age-structured historical kernel computes adult migration terms but omits them from the returned derivatives. The Python edition follows the equations with adult migration by default, and exposes the historical omission through the explicit legacy option. The exterior reservoir remains fixed in both models.
