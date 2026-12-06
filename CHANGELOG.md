# antoglz/miRdeX-nf: Changelog

All notable changes to `miRdeX-nf` will be documented here.
The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0dev] - [Unreleased]

### Changed
- Updated `nf-core` modules and subworkflows to their latest versions.
- Guarded `saveAs` closures in `conf/modules.config` with `binding.hasVariable('meta')` for safe static config evaluation.
- Aligned `nextflow_schema.json`, `nextflow.config` manifest, and subworkflow `meta.yml` files with `nf-core/tools` v4 standards.

## [1.0.0] - 2025-11-23

### Added
- Initial public release.
- Basic miRNA differential expression workflow.
- Support for Docker, Singularity, and Conda profiles.
