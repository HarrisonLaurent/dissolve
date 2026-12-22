// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (c) 2026 Team Dissolve and contributors

#include "classes/configuration.h"
#include "gui/render/renderableData1D.h"
#include "gui/render/renderableData2D.h"
#include "main/dissolve.h"
#include "modules/pairIntE/pairIntE.h"
#include "modules/pairIntE/gui/pairIntEWidget.h"

PairIntEModuleWidget::PairIntEModuleWidget(QWidget *parent, PairIntEModule *module, Dissolve &dissolve)
    : ModuleWidget(parent, dissolve), module_(module)
{
    // Set up user interface
    ui_.setupUi(this);

    // Set up RDF graph
    rdfGraph_ = ui_.RDFPlotWidget->dataViewer();

    View &rdfView = rdfGraph_->view();
    rdfView.setViewType(View::FlatXYView);
    rdfView.axes().setTitle(0, "\\it{r}, \\sym{angstrom}");
    rdfView.axes().setMax(0, 10.0);
    rdfView.axes().setTitle(1, "g(r)");
    rdfView.axes().setMin(1, 0.0);
    rdfView.axes().setMax(1, 1.0);
    rdfView.setAutoFollowType(View::AllAutoFollow);

    // Set up Angle graph
    //angleGraph_ = ui_.AnglePlotWidget->dataViewer();

    //View &angleView = angleGraph_->view();
    //angleView.setViewType(View::FlatXYView);
    //angleView.axes().setTitle(0, "Angle, \\sym{degree}");
    //angleView.axes().setRange(0, 0.0, 180.0);
    //angleView.axes().setTitle(1, "Normalised Population");
    //angleView.axes().setRange(1, 0.0, 5.0);
    //angleView.setAutoFollowType(View::AllAutoFollow);

    // Set up Distance-Angle graph
    //dAngleGraph_ = ui_.DAnglePlotWidget->dataViewer();

    //View &dAngleView = dAngleGraph_->view();
    //dAngleView.setViewType(View::FlatXYView);
    //dAngleView.axes().setTitle(0, "\\it{r}, \\sym{angstrom}");
    //dAngleView.axes().setRange(0, 0.0, 5.0);
    //dAngleView.axes().setTitle(1, "Angle, \\sym{degree}");
    //dAngleView.axes().setRange(1, 0.0, 180.0);
    //dAngleView.axes().setTitle(2, "Normalised Population");
    //dAngleView.axes().setRange(2, 0.0, 0.01);
    //dAngleView.setAutoFollowType(View::AllAutoFollow);

    // Set up Energy graph
    pairIntEGraph_ = ui_.PairIntEPlotWidget->dataViewer();

    View &pairIntEView = pairIntEGraph_->view();
    pairIntEView.setViewType(View::FlatXYView);
    pairIntEView.axes().setTitle(0, "Energy, kJ/mol");
    pairIntEView.axes().setRange(0, -500.0, 100.0);
    pairIntEView.axes().setTitle(1, "Normalised Population");
    pairIntEView.axes().setRange(1, 0.0, 5.0);
    pairIntEView.setAutoFollowType(View::AllAutoFollow);

    // Set up Energy-Angle graph
    eAngleGraph_ = ui_.EAnglePlotWidget->dataViewer();

    View &eAngleView = eAngleGraph_->view();
    eAngleView.setViewType(View::FlatXYView);
    eAngleView.axes().setTitle(0, "Angle, \\sym{degree}");
    eAngleView.axes().setRange(0, 0.0, 180.0);
    eAngleView.axes().setTitle(1, "Energy, kJ/mol");
    eAngleView.axes().setRange(1, -500.0, 100.0);
    eAngleView.axes().setTitle(2, "Normalised Population");
    //eAngleView.axes().setRange(2, 0.0, 0.01);
    eAngleView.setAutoFollowType(View::AllAutoFollow);

    // Set up Energy-Distance graph
    eDistGraph_ = ui_.EDistPlotWidget->dataViewer();

    View &eDistView = eDistGraph_->view();
    eDistView.setViewType(View::FlatXYView);
    eDistView.axes().setTitle(0, "\\it{r}, \\sym{angstrom}");
    eDistView.axes().setRange(0, 0.0, 5.0);
    eDistView.axes().setTitle(1, "Energy, kJ/mol");
    eDistView.axes().setRange(1, -500.0, 100.0);
    eDistView.axes().setTitle(2, "Normalised Population");
    eDistView.axes().setRange(2, 0.0, 0.01);
    eDistView.setAutoFollowType(View::AllAutoFollow);
    
    refreshing_ = false;
}

/*
 * UI
 */

// Update controls within widget
void PairIntEModuleWidget::updateControls(const Flags<ModuleWidget::UpdateFlags> &updateFlags)
{
    if (updateFlags.isSet(ModuleWidget::RecreateRenderablesFlag))
        rdfGraph_->clearRenderables();
        pairIntEGraph_->clearRenderables();
        eAngleGraph_->clearRenderables();
        eDistGraph_->clearRenderables();

    // Calculated B...C RDF
    if (rdfGraph_->renderables().empty())
        rdfGraph_->createRenderable<RenderableData1D>(std::format("{}//RDF(BC)", module_->name()), "B...C g(r)")
            ->setColour(StockColours::BlueStockColour);

    // Calculated angle histogram
    //if (angleGraph_->renderables().empty())
    //    angleGraph_->createRenderable<RenderableData1D>(std::format("{}//Angle(ABC)", module_->name()), "A-B...C Angle")
    //        ->setColour(StockColours::RedStockColour);

    // Calculated distance-angle map
    //if (dAngleGraph_->renderables().empty())
    //{
    //    auto x = dAngleGraph_->createRenderable<RenderableData2D>(std::format("{}//DAngle(A-BC)", module_->name()),
    //                                                              "B...C vs A-B...C");
    //    x->colour().setStyle(ColourDefinition::HSVGradientStyle);
    //}

    // Calculated energy histogram
    if (pairIntEGraph_->renderables().empty())
        pairIntEGraph_->createRenderable<RenderableData1D>(std::format("{}//Energy (BC)", module_->name()), "Molecule B - Molecule C Energy")
            ->setColour(StockColours::PurpleStockColour);

    // Calculated angle-energy map
    if (eAngleGraph_->renderables().empty())
    {
        auto x = eAngleGraph_->createRenderable<RenderableData2D>(std::format("{}//EAngle(A-BC)", module_->name()),
                                                                  "Energy vs A-B...C");
        x->colour().setStyle(ColourDefinition::HSVGradientStyle);
    }

    // Calculated distance-energy map
    if (eDistGraph_->renderables().empty())
    {
        auto x = eDistGraph_->createRenderable<RenderableData2D>(std::format("{}//EDist(B-C)", module_->name()),
                                                                  "Energy vs B-C distance");
        x->colour().setStyle(ColourDefinition::HSVGradientStyle);
    }

    // Validate renderables if they need it
    rdfGraph_->validateRenderables(dissolve_.processingModuleData());
    //angleGraph_->validateRenderables(dissolve_.processingModuleData());
    //dAngleGraph_->validateRenderables(dissolve_.processingModuleData());
    pairIntEGraph_->validateRenderables(dissolve_.processingModuleData());
    eAngleGraph_->validateRenderables(dissolve_.processingModuleData());
    eDistGraph_->validateRenderables(dissolve_.processingModuleData());

    ui_.RDFPlotWidget->updateToolbar();
    //ui_.AnglePlotWidget->updateToolbar();
    //ui_.DAnglePlotWidget->updateToolbar();
    ui_.PairIntEPlotWidget->updateToolbar();
    ui_.EAnglePlotWidget->updateToolbar();
    ui_.EDistPlotWidget->updateToolbar();

    rdfGraph_->postRedisplay();
    //angleGraph_->postRedisplay();
    //dAngleGraph_->postRedisplay();
    pairIntEGraph_->postRedisplay();
    eAngleGraph_->postRedisplay();
    eDistGraph_->postRedisplay();
}
