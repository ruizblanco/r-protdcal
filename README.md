# r-protdcal

Experimental R interface to ProtDCal. Development is in progress; descriptor
execution, a complete capability catalog, and inference-ready replay are not
yet implemented.

The current catalog and native configuration readers cover a limited set of
documented identifiers. They retain unverified status and reject unknown or
ambiguous inputs. Residue-property weighting of 3D topographic indices is
forbidden; 3D topographic tags are not yet accepted because the engine's unit
weight syntax has not been verified. This is a temporary validation limitation,
not an intended exclusion of unweighted 3D indices.

The isolated development dependencies are listed in `environment.yml`.
ProtDCal and the reference articles are not bundled in the R package. See
`R_PACKAGE_IMPLEMENTATION_PLAN.md` for the staged implementation plan and
the required scientific and engine verification work.

`pdc_engine()` records an external JAR location; `pdc_doctor()` checks the
JAR manifest, its declared class-path files, configuration resources, SHA-256
fingerprints, and the Java version. It does not execute the JAR. A successful
diagnostic does not establish engine compatibility or numerical correctness;
execution remains unverified.