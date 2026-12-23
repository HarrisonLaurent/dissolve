// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#pragma once

#include "io/export/data1D.h"
#include "io/export/data2D.h"
#include "module/module.h"

// Forward Declarations
class SpeciesSite;

// Calculate Distance-Angle Module
class PairIntEModule : public Module
{
    public:
    PairIntEModule();
    ~PairIntEModule() override = default;

    /*
     * Definition
     */
    private:
    // Target configuration
    Configuration *targetConfiguration_{nullptr};
    // Whether to exclude correlations between B and C sites on the same molecule
    bool excludeSameMolecule_{false};
    // Range (min, max, binwidth) of distance axis
    Vec3<double> distanceRange_{0.0, 10.0, 0.05};
    // Range (min, max, binwidth) of angle axis
    Vec3<double> angleRange_{0.0, 180.0, 1.0};
    // Maximum B-C site separation for energy histogram and eAngle calculations
    double eBCCutoff_{10.0};
    double eAngleCutoff_{10.0};
    // Whether the angular range should be considered symmetric about 90
    bool symmetric_{false};
    // Range (min, max, binwidth) of energy axis
    Vec3<double> energyRange_{-400.0, 100.0, 1.0};
    // Target SpeciesSite definitions
    std::vector<const SpeciesSite *> a_, b_, c_;
    // Export file and format for RDF
    Data1DExportFileFormat exportFileAndFormatRDF_;
    // Export file and format for Angle
    Data1DExportFileFormat exportFileAndFormatAngle_;
    // Export file and format for DAngle
    Data2DExportFileFormat exportFileAndFormatDAngle_;
    // Export file and format for PairIntE
    Data1DExportFileFormat exportFileAndFormatPairIntE_;
    // Export file and format for EAngle
    Data2DExportFileFormat exportFileAndFormatEAngle_;
    // Export file and format for EDist
    Data2DExportFileFormat exportFileAndFormatEDist_;

    /*
     * Processing
     */
    private:
    // Run main processing
    Module::ExecutionResult process(ModuleContext &moduleContext) override;
};
