// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "analyser/dataExporter.h"
#include "analyser/dataOperator1D.h"
#include "analyser/dataOperator2D.h"
#include "analyser/siteSelector.h"
#include "base/sysFunc.h"
#include "kernels/energy.h"
#include "kernels/producer.h"
#include "main/dissolve.h"
#include "math/histogram1D.h"
#include "math/histogram2D.h"
#include "module/context.h"
#include "modules/pairIntE/pairIntE.h"

// Run main processing
Module::ExecutionResult PairIntEModule::process(ModuleContext &moduleContext)
{
    auto &processingData = moduleContext.dissolve().processingModuleData();
	auto energyKernel = KernelProducer::energyKernel(targetConfiguration_, moduleContext.processPool(), moduleContext.dissolve().potentialMap());

    // Select site A
    SiteSelector a(targetConfiguration_, a_);

    // Select site B
    SiteSelector b(targetConfiguration_, b_);

    // Select site C
    SiteSelector c(targetConfiguration_, c_);

    // RDF(B-C)
    auto [rBC, rABStatus] = processingData.realiseIf<Histogram1D>("rBC", name(), GenericItem::InRestartFileFlag);
    if (rABStatus == GenericItem::ItemStatus::Created)
        rBC.initialise(distanceRange_.x, distanceRange_.y, distanceRange_.z);

    // Angle(A-B-C)
    auto [aABC, aABCStatus] = processingData.realiseIf<Histogram1D>("aABC", name(), GenericItem::InRestartFileFlag);
    if (aABCStatus == GenericItem::ItemStatus::Created)
        aABC.initialise(angleRange_.x, angleRange_.y, angleRange_.z);

    // DAngle(A-BC)
    auto [dAngle, dAngleStatus] = processingData.realiseIf<Histogram2D>("dAngle", name(), GenericItem::InRestartFileFlag);
    if (dAngleStatus == GenericItem::ItemStatus::Created)
        dAngle.initialise(distanceRange_.x, distanceRange_.y, distanceRange_.z, angleRange_.x, angleRange_.y, angleRange_.z);
    
    // Energy(MolB-MolC)
    auto [eBC, eBCStatus] = processingData.realiseIf<Histogram1D>("eBC", name(), GenericItem::InRestartFileFlag);
    if (eBCStatus == GenericItem::ItemStatus::Created)
        eBC.initialise(energyRange_.x, energyRange_.y, energyRange_.z);

    // EAngle(A-BC)
    auto [eAngle, eAngleStatus] = processingData.realiseIf<Histogram2D>("eAngle", name(), GenericItem::InRestartFileFlag);
    if (eAngleStatus == GenericItem::ItemStatus::Created)
        eAngle.initialise(angleRange_.x, angleRange_.y, angleRange_.z, energyRange_.x, energyRange_.y, energyRange_.z);

    // EDist(B-C)
    auto [eDist, eDistStatus] = processingData.realiseIf<Histogram2D>("eDist", name(), GenericItem::InRestartFileFlag);
    if (eDistStatus == GenericItem::ItemStatus::Created)
        eDist.initialise(distanceRange_.x, distanceRange_.y, distanceRange_.z, energyRange_.x, energyRange_.y, energyRange_.z);
    
    dAngle.zeroBins();
    rBC.zeroBins();
    aABC.zeroBins();
    eAngle.zeroBins();
    eDist.zeroBins();
    eBC.zeroBins();
    
    // Site statistics
    auto nASelections = 1;
    auto nAAvailable = a.sites().size(), nACumulative = a.sites().size();
    auto nBSelections = nAAvailable;
    auto nBAvailable = 0l, nBCumulative = 0l;
    auto nCSelections = 0;
    auto nCAvailable = 0l, nCCumulative = 0l;

    for (const auto &[siteA, indexA] : a.sites())
    {
        for (const auto &[siteB, indexB] : b.sites())
        {

            if (siteB->molecule() != siteA->molecule())
                continue;

            ++nBCumulative;
            ++nCSelections;
            ++nBAvailable;

            for (const auto &[siteC, indexC] : c.sites())
            {
                if (excludeSameMolecule_ && (siteC->molecule() == siteB->molecule()))
                    continue;

                ++nCCumulative;
                ++nCAvailable;

                auto distanceBC = targetConfiguration_->box()->minimumDistance(siteB->origin(), siteC->origin());
                auto angle = targetConfiguration_->box()->angleInDegrees(siteA->origin(), siteB->origin(), siteC->origin());
				bool includeEBC = distanceBC <= eBCCutoff_;
				bool includeEAngle = distanceBC <= eAngleCutoff_;
    	auto molB = siteB->molecule();
	    auto molC = siteC->molecule();

	    double pairEnergy = 0.0;

		// Print the molecular pair being analysed
        //Messenger::print(
        //    "PairIntE: Calculating interaction between Molecule {} and Molecule {}\n",
        //    molB->arrayIndex(),
        //    molC->arrayIndex());

	    for (auto *atomB : molB->atoms())
	    {
    		    for (auto *atomC : molC->atoms())
    		    {
        		    auto r =
            		    targetConfiguration_->box()->minimumDistance(
                		    atomB->r(),
                		    atomC->r());

        		    pairEnergy +=
            			    energyKernel->pairPotentialEnergy(
                			    *atomB,
                			    *atomC,
                			    r);
    		    }
	    }

		double pairEnergyHist = 0.0;

        // Calculate energy only when the B-C distance satisfies the cutoff
        if (includeEBC)
        {
            for (auto *atomB : molB->atoms())
            {
                for (auto *atomC : molC->atoms())
                {
                    auto r =
                        targetConfiguration_->box()->minimumDistance(
                            atomB->r(),
                            atomC->r());

                    pairEnergyHist +=
                        energyKernel->pairPotentialEnergy(
                            *atomB,
                            *atomC,
                            r);
                }
            }
        }

		double pairEnergyAngle = 0.0;

        // Calculate energy only when the B-C distance satisfies the cutoff
        if (includeEAngle)
        {
            for (auto *atomB : molB->atoms())
            {
                for (auto *atomC : molC->atoms())
                {
                    auto r =
                        targetConfiguration_->box()->minimumDistance(
                            atomB->r(),
                            atomC->r());

                    pairEnergyAngle +=
                        energyKernel->pairPotentialEnergy(
                            *atomB,
                            *atomC,
                            r);
                }
            }
        }


		// Print total intermolecular interaction energy
        //Messenger::print(
        //    "PairIntE: Molecule {} - Molecule {} | Total E = {:.6f} kJ/mol\n",
        //    molB->arrayIndex(),
        //    molC->arrayIndex(),
        //    pairEnergy);

        // Print corresponding site separation and angle
        //Messenger::print(
        //    "PairIntE: Distance BC = {:.4f} A | Angle ABC = {:.4f} degrees\n",
        //    distanceBC,
        //    angle);

        //Messenger::print("\n");
                
                if (symmetric_ && angle > 90.0)
                    angle = 180.0 - angle;

                if (dAngle.bin(distanceBC, angle))
                {
                    rBC.bin(distanceBC);
                    aABC.bin(angle);
					eDist.bin(distanceBC,pairEnergy);
                }
				if (includeEBC)
                {
                    eBC.bin(pairEnergyHist);
                }
				if (includeEAngle)
                {
                    eAngle.bin(angle,pairEnergyAngle);
                }
            }
        }
    }

    // Accumulate histograms
    dAngle.accumulate();
    rBC.accumulate();
    aABC.accumulate();
    eAngle.accumulate();
    eDist.accumulate();
    eBC.accumulate();

    // RDF(B-C)
    auto &rBCNormalised = processingData.realise<Data1D>("RDF(BC)", name(), GenericItem::InRestartFileFlag);
    rBCNormalised = rBC.accumulatedData();
    DataOperator1D rBCNormaliser(rBCNormalised);
    // Normalise by A site population
    rBCNormaliser.divide(double(nACumulative) / nASelections);
    // Normalise by B site population
    rBCNormaliser.divide(double(nBCumulative) / nBSelections);
    // Normalise by C site population density
    rBCNormaliser.divide((double(nCAvailable) / nCSelections) / targetConfiguration_->box()->volume());
    // Normalise by spherical shell
    rBCNormaliser.normaliseBySphericalShell();

    auto &aABCNormalised = processingData.realise<Data1D>("Angle(ABC)", name(), GenericItem::InRestartFileFlag);
    aABCNormalised = aABC.accumulatedData();
    DataOperator1D aABCNormaliser(aABCNormalised);
    // Normalise by value / sin(x)
    aABCNormaliser.operate([](const auto &x, const auto &xDelta, const auto &value) { return value / sin(x / DEGRAD); });
    // Normalise to 1.0
    aABCNormaliser.normaliseSumTo();

    auto &dAngleNormalised = processingData.realise<Data2D>("DAngle(A-BC)", name(), GenericItem::InRestartFileFlag);
    dAngleNormalised = dAngle.accumulatedData();
    DataOperator2D dAngleNormaliser(dAngleNormalised);
    // Normalise by value / sin(y) / sin(yDelta)
    dAngleNormaliser.operate([&](const auto &x, const auto &xDelta, const auto &y, const auto &yDelta, const auto &value)
                             { return (symmetric_ ? value : value * 2.0) / sin(y / DEGRAD) / sin(yDelta / DEGRAD); });
    // Normalise by A site population
    dAngleNormaliser.divide(double(nACumulative) / nASelections);
    // Normalise by B site population density
    dAngleNormaliser.divide((double(nBAvailable) / nBSelections) / targetConfiguration_->box()->volume());
    // Normalise by spherical shell
    dAngleNormaliser.normaliseBySphericalShell();

    // Energy(MolB-MolC)
    //constexpr double N_A = 6.02214076e23;
    auto &eBCNormalised = processingData.realise<Data1D>("Energy (BC)", name(), GenericItem::InRestartFileFlag);
    eBCNormalised = eBC.accumulatedData();
    DataOperator1D eBCNormaliser(eBCNormalised);
    // Normalise to 1.0
    eBCNormaliser.normaliseSumTo();
	// Put energy into units of kJ/mol
    eBCNormaliser.divide(1);

    // EAngle(A-BC)
    auto &eAngleNormalised = processingData.realise<Data2D>("EAngle(A-BC)", name(), GenericItem::InRestartFileFlag);
    eAngleNormalised = eAngle.accumulatedData();
    DataOperator2D eAngleNormaliser(eAngleNormalised);
    // Normalise by value / sin(x) / sin(xDelta)
    eAngleNormaliser.operate([&](const auto &x, const auto &xDelta, const auto &y, const auto &yDelta, const auto &value)
                             { return (symmetric_ ? value : value * 2.0) / sin(x / DEGRAD) / sin(xDelta / DEGRAD); });
	// Normalise by A site population
    eAngleNormaliser.divide(double(nACumulative) / nASelections);
    // Normalise by B site population density
    eAngleNormaliser.divide((double(nBAvailable) / nBSelections) / targetConfiguration_->box()->volume());
	// Normalise to 1.0
    eAngleNormaliser.normaliseSumTo();
    // Put energy into units of kJ/mol
    eBCNormaliser.divide(1);

    // EDist (B-C)
    auto &eDistNormalised = processingData.realise<Data2D>("EDist(B-C)", name(), GenericItem::InRestartFileFlag);
    eDistNormalised = eDist.accumulatedData();
    DataOperator2D eDistNormaliser(eDistNormalised);
    // Normalise by A site population
    eDistNormaliser.divide(double(nACumulative) / nASelections);
    // Normalise by B site population density
    eDistNormaliser.divide((double(nBAvailable) / nBSelections) / targetConfiguration_->box()->volume());
    // Normalise by spherical shell
    eDistNormaliser.normaliseBySphericalShell();
    // Put energy into units of kJ/mol
    eBCNormaliser.divide(1);


    // Save RDF(A-B) data?
    if (!DataExporter<Data1D, Data1DExportFileFormat>::exportData(rBCNormalised, exportFileAndFormatRDF_,
                                                                  moduleContext.processPool()))
        return ExecutionResult::Failed;

    // Save Angle(A-B-C) data?
    if (!DataExporter<Data1D, Data1DExportFileFormat>::exportData(aABCNormalised, exportFileAndFormatAngle_,
                                                                  moduleContext.processPool()))
        return ExecutionResult::Failed;

    // Save DAngle(A-(B-C)) data?
    if (!DataExporter<Data2D, Data2DExportFileFormat>::exportData(dAngleNormalised, exportFileAndFormatDAngle_,
                                                                  moduleContext.processPool()))
        return ExecutionResult::Failed;

    // Save Energy(B-C) data?
    if (!DataExporter<Data1D, Data1DExportFileFormat>::exportData(eBCNormalised, exportFileAndFormatPairIntE_,
                                                                  moduleContext.processPool()))
        return ExecutionResult::Failed;

    // Save EAngle(A-(B-C)) data?
    if (!DataExporter<Data2D, Data2DExportFileFormat>::exportData(eAngleNormalised, exportFileAndFormatEAngle_,
                                                                  moduleContext.processPool()))
        return ExecutionResult::Failed;

    // Save EDist(B-C) data?
    if (!DataExporter<Data2D, Data2DExportFileFormat>::exportData(eDistNormalised, exportFileAndFormatEDist_,
                                                                  moduleContext.processPool()))
        return ExecutionResult::Failed;

    return ExecutionResult::Success;
}
