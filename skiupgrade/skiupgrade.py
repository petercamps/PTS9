#!/usr/bin/env python
# -*- coding: utf8 -*-
# *****************************************************************
# **       PTS -- Python Toolkit for working with SKIRT          **
# **       © Astronomical Observatory, Ghent University          **
# *****************************************************************

## \package pts.skiupgrade.skiupgrade Contains the upgradeSkiFile function for upgrading SKIRT parameter files
#
# The upgradeSkiFile function in this module allows upgrading SKIRT parameter files (\em ski files)
# between versions of SKIRT 9.

# -----------------------------------------------------------------

import logging
import re
import pts.simulation as sm
import pts.utils as ut

# -----------------------------------------------------------------

## This function upgrades the specified SKIRT 9 parameter file (\em ski file) so that it becomes appropriate for the
# latest SKIRT 9 version. The upgrade process supports all ski files created by the SKIRT project version 9 tools
# (including the SKIRT command line Q&A and the graphical MakeUp wizard) since SKIRT 9 was publicly released.
# Ski files created for older SKIRT versions (such as SKIRT 7 and 8) cannot be upgraded to SKIRT 9 automatically.
# The function logs an appropriate error message when an unsupported file is specified.
#
# The function accepts three arguments:
# - inpath: the absolute or relative path to the ski file to be handled; the filename extension should be ".ski"
# - backup: if the input ski file needs upgrading and \em backup is True (the default), a copy of the input ski file
#           is created with a filename including a time stamp and ending with "_backupski.xml"
# - replace: if the input ski file needs upgrading and \em replace is True (the default), the input ski file is
#            overwritten by the upgraded version; otherwise it is saved as a new file using a similar filename ending
#            with "_upgradedski.xml"
#
def upgradeSkiFile(inpath, *, backup=True, replace=True):
    # load the ski file
    inpath = ut.absPath(inpath)
    try:
        ski = sm.SkiFile(inpath)
    except SyntaxError:
        logging.error("File does not contain well-formed XML: {}".format(inpath))
        return

    # verify the ski file format version
    try:
        version = ski.getStringAttribute("/skirt-simulation-hierarchy", "format")
    except ValueError:
        logging.error("XML file does not have ski file format: {}".format(inpath))
        return
    if version!="9":
        logging.error("Ski file is older than version 9: {}".format(inpath))
        return

    # report the changes that cannot be performed automatically
    _reportManualChanges(ski, inpath)

    # perform the upgrade in the XML tree in memory, keeping track of whether the contents has actually changed
    changed = _upgradeImportFiles(ski, inpath)
    for condition,templates in _getUpgradeDefinitions():
        changed |= ski.transformIf(condition, templates)
    changed |= _upgradeCustomStateIndices(ski, inpath)

    # save the upgraded version if needed
    if changed:
        if backup:
            inpath.rename(inpath.with_name(inpath.stem + "_" + ut.timestamp() + "_backupski.xml"))
        if replace:
            ski.saveTo(inpath)
            logging.warning("Ski file UPGRADED:  {}".format(inpath))
        else:
            outpath = inpath.with_name(inpath.stem + "_upgradedski.xml")
            ski.saveTo(outpath)
            logging.warning("Ski file UPGRADED:  {} --> {}".format(inpath, outpath.name))
    else:
        logging.info("Ski file unchanged: {}".format(inpath))

# -----------------------------------------------------------------

## This private function returns a sequence of 2-tuples, each defining the XPath condition and XSLT template
# for a single modification to the ski file format.
#
# Using XSLT is extremely flexible, but unfortunately the XSLT language is fairly obscure an thus has a steep
# learning curve. To alleviate this problem to some extent, we provide a set of functions that generate
# upgrade definitions for specific types of changes, such as, for example, changing the name of a property.
# That way, as soon as the XSLT sheet for a particular type of change has been developed, it can be more easily
# reused for other, similar changes. As a result, this function consists of a sequence of calls to definition
# generators. New generators will have to be added as the need arises.
#
# The comments before each set of generator calls identifies the change in the SKIRT 9 code
# requiring the corresponding ski file modification(s).
#
def _getUpgradeDefinitions():
    # construct dictionaries used by the upgrade definitions replacing existing probes by form probes (see below)
    propsAtPositionsForm = dict(filename=None, useColumns=None)
    propsLinearCutForm = dict(numSamples=None, startX=None, startY=None, startZ=None, endX=None, endY=None, endZ=None)
    propsMeridionalCutForm = dict(numSamples=None, radius=None, azimuth=None)
    grid = "//MediumSystem/grid/*"
    propsPlanarCutsForm = dict(minX=grid, maxX=grid, minY=grid, maxY=grid, minZ=grid, maxZ=grid,
                               positionX=None, positionY=None, positionZ=None,
                               numPixelsX=None, numPixelsY=None, numPixelsZ=None)
    propsParallelProjectionForm = dict(inclination=None, azimuth=None, roll=None,
                                       fieldOfViewX=None, numPixelsX=None, centerX=None,
                                       fieldOfViewY=None, numPixelsY=None, centerY=None)
    propsAllSkyProjectionForm = dict(numPixelsY=None, observerX=None, observerY=None, observerZ=None,
                                     crossX=None, crossY=None, crossZ=None, upX=None, upY=None, upZ=None)

    # construct the list of upgrade definitions
    return [
        # SKIRT update (15 jan 2020): replace single bulk velocity with velocity field for geometric sources and media
        # !!! We just remove the zero-velocity components without upgrading non-zero velocities
        # !!! A true upgrade is hard to implement and would be applicable to very few ski files
        _removeScalarPropertyWithValue("GeometricSource", "velocityX", "0 "),
        _removeScalarPropertyWithValue("GeometricSource", "velocityY", "0 "),
        _removeScalarPropertyWithValue("GeometricSource", "velocityZ", "0 "),
        _removeScalarPropertyWithValue("GeometricMedium", "velocityX", "0 "),
        _removeScalarPropertyWithValue("GeometricMedium", "velocityY", "0 "),
        _removeScalarPropertyWithValue("GeometricMedium", "velocityZ", "0 "),

        # SKIRT update (4 feb 2021): change base type for SED properties of Lya SED decorators to continuous SED
        _changeCompoundPropertyBaseType("LyaSEDDecorator", "sedOriginal", "SED", "ContSED"),
        _changeCompoundPropertyBaseType("LyaSEDDecorator", "sedLymanAlpha", "SED", "ContSED"),
        _changeCompoundPropertyBaseType("LyaSEDFamilyDecorator", "sedLymanAlpha", "SED", "ContSED"),

        # SKIRT update (oct/nov 2021): reorganize simulation mode and medium options to enable gas emission
        # -- simulation mode and top-level iterate options
        _adjustLyaExtinctionMode(),
        _adjustDustSelfAbsorptionMode(),
        _moveScalarProperty("DynamicStateOptions", "hasDynamicState", "MonteCarloSimulation", "iterateMediumState"),
        # -- radiation field options
        _addMediumSystemOptions("RadiationFieldOptions", "ExtinctionOnlyOptions"),
        _addMediumSystemOptions("RadiationFieldOptions", "DustEmissionOptions"),
        _moveScalarProperty("ExtinctionOnlyOptions", "storeRadiationField", "RadiationFieldOptions"),
        _copyCompoundProperty("ExtinctionOnlyOptions", "radiationFieldWLG", "RadiationFieldOptions"),
        _removeCompoundProperty("ExtinctionOnlyOptions", "radiationFieldWLG"),
        _copyCompoundProperty("DustEmissionOptions", "radiationFieldWLG", "RadiationFieldOptions"),
        _removeCompoundProperty("DustEmissionOptions", "radiationFieldWLG"),
        # -- sampling options
        _addMediumSystemOptions("SamplingOptions", "MediumSystem", "numDensitySamples"),
        _moveScalarProperty("MediumSystem", "numDensitySamples", "SamplingOptions"),
        # -- iteration options
        _addMediumSystemOptions("IterationOptions", "DynamicStateOptions"),
        _addMediumSystemOptions("IterationOptions", "DustSelfAbsorptionOptions"),
        _moveScalarProperty("DynamicStateOptions", "minIterations", "IterationOptions", "minPrimaryIterations"),
        _moveScalarProperty("DynamicStateOptions", "maxIterations", "IterationOptions", "maxPrimaryIterations"),
        _moveScalarProperty("DynamicStateOptions", "iterationPacketsMultiplier",
                            "IterationOptions", "primaryIterationPacketsMultiplier"),
        _moveScalarProperty("DustSelfAbsorptionOptions", "minIterations", "IterationOptions", "minSecondaryIterations"),
        _moveScalarProperty("DustSelfAbsorptionOptions", "maxIterations", "IterationOptions", "maxSecondaryIterations"),
        _moveScalarProperty("DustSelfAbsorptionOptions", "iterationPacketsMultiplier",
                            "IterationOptions", "secondaryIterationPacketsMultiplier"),
        # -- secondary emission options
        _addMediumSystemOptions("SecondaryEmissionOptions", "DustEmissionOptions"),
        _moveScalarProperty("DustEmissionOptions", "storeEmissionRadiationField", "SecondaryEmissionOptions"),
        _moveScalarProperty("DustEmissionOptions", "secondaryPacketsMultiplier", "SecondaryEmissionOptions"),
        _moveScalarProperty("DustEmissionOptions", "spatialBias", "SecondaryEmissionOptions"),
        # -- dust emission options
        _moveScalarProperty("DustSelfAbsorptionOptions", "maxFractionOfPrimary", "DustEmissionOptions"),
        _moveScalarProperty("DustSelfAbsorptionOptions", "maxFractionOfPrevious", "DustEmissionOptions"),
        # obsolete option sets
        _removeCompoundProperty("MediumSystem", "extinctionOnlyOptions"),
        _removeCompoundProperty("MediumSystem", "dustSelfAbsorptionOptions"),

        # SKIRT update (may 2022): introduce form probes, replacing many existing probes
        _changeTypeName("SpatialGridConvergenceProbe", "ConvergenceInfoProbe"),
        _changeTypeName("DefaultMediaDensityCutsProbe", "ConvergenceCutsProbe"),
        # PerCellForm
        _changeToFormProbe("DustTemperaturePerCellProbe", "TemperatureProbe", "PerCellForm",
                            dict(probeName=None, probeAfter="Run"), dict()),
        _changeToFormProbe("ElectronTemperaturePerCellProbe", "TemperatureProbe", "PerCellForm",
                            dict(probeName=None, probeAfter="Setup"), dict()),
        _changeToFormProbe("GasTemperaturePerCellProbe", "TemperatureProbe", "PerCellForm",
                            dict(probeName=None, probeAfter=None), dict()),
        _changeToFormProbe("MetallicityPerCellProbe", "MetallicityProbe", "PerCellForm",
                            dict(probeName=None, probeAfter=None), dict()),
        _changeToFormProbe("MediumVelocityPerCellProbe", "VelocityProbe", "PerCellForm",
                            dict(probeName=None), dict()),
        _changeToFormProbe("MagneticFieldPerCellProbe", "MagneticFieldProbe", "PerCellForm",
                            dict(probeName=None), dict()),
        _changeToFormProbe("CustomStatePerCellProbe", "CustomStateProbe", "PerCellForm",
                            dict(probeName=None, probeAfter=None), dict()),
        _changeToFormProbe("RadiationFieldPerCellProbe", "RadiationFieldProbe", "PerCellForm",
                            dict(probeName=None, writeWavelengthGrid=None), dict()),
        # DefaultCutsForm
        _changeToFormProbe("DefaultDustTemperatureCutsProbe", "TemperatureProbe", "DefaultCutsForm",
                            dict(probeName=None, probeAfter="Run"), dict()),
        _changeToFormProbe("DefaultElectronTemperatureCutsProbe", "TemperatureProbe", "DefaultCutsForm",
                            dict(probeName=None, probeAfter="Setup"), dict()),
        _changeToFormProbe("DefaultGasTemperatureCutsProbe", "TemperatureProbe", "DefaultCutsForm",
                            dict(probeName=None, probeAfter=None), dict()),
        _changeToFormProbe("DefaultMetallicityCutsProbe", "MetallicityProbe", "DefaultCutsForm",
                            dict(probeName=None, probeAfter=None), dict()),
        _changeToFormProbe("DefaultMediumVelocityCutsProbe", "VelocityProbe", "DefaultCutsForm",
                            dict(probeName=None), dict()),
        _changeToFormProbe("DefaultMagneticFieldCutsProbe", "MagneticFieldProbe", "DefaultCutsForm",
                            dict(probeName=None), dict()),
        _changeToFormProbe("DefaultCustomStateCutsProbe", "CustomStateProbe", "DefaultCutsForm",
                            dict(probeName=None, probeAfter=None), dict()),
        _changeToFormProbe("DefaultRadiationFieldCutsProbe", "RadiationFieldProbe", "DefaultCutsForm",
                            dict(probeName=None, writeWavelengthGrid=None), dict()),
        # AtPositionsForm
        _changeToFormProbe("RadiationFieldAtPositionsProbe", "RadiationFieldProbe", "AtPositionsForm",
                            dict(probeName=None, writeWavelengthGrid=None), propsAtPositionsForm),
        # LinearCutForm
        _changeToFormProbe("LinearDustTemperatureCutProbe", "TemperatureProbe", "LinearCutForm",
                            dict(probeName=None, probeAfter="Run"), propsLinearCutForm),
        # MeridionalCutForm
        _changeToFormProbe("MeridionalDustTemperatureCutProbe", "TemperatureProbe", "MeridionalCutForm",
                            dict(probeName=None, probeAfter="Run"), propsMeridionalCutForm),
        # PlanarCutsForm
        _changeToFormProbe("PlanarMediaDensityCutsProbe", "DensityProbe", "PlanarCutsForm",
                            dict(probeName=None, probeAfter=None), propsPlanarCutsForm),
        _changeToFormProbe("PlanarDustTemperatureCutsProbe", "TemperatureProbe", "PlanarCutsForm",
                            dict(probeName=None, probeAfter="Run"), propsPlanarCutsForm),
        _changeToFormProbe("PlanarElectronTemperatureCutsProbe", "TemperatureProbe", "PlanarCutsForm",
                            dict(probeName=None, probeAfter="Setup"), propsPlanarCutsForm),
        _changeToFormProbe("PlanarGasTemperatureCutsProbe", "TemperatureProbe", "PlanarCutsForm",
                            dict(probeName=None, probeAfter=None), propsPlanarCutsForm),
        _changeToFormProbe("PlanarMetallicityCutsProbe", "MetallicityProbe", "PlanarCutsForm",
                            dict(probeName=None, probeAfter=None), propsPlanarCutsForm),
        _changeToFormProbe("PlanarMediumVelocityCutsProbe", "VelocityProbe", "PlanarCutsForm",
                            dict(probeName=None), propsPlanarCutsForm),
        _changeToFormProbe("PlanarMagneticFieldCutsProbe", "MagneticFieldProbe", "PlanarCutsForm",
                            dict(probeName=None), propsPlanarCutsForm),
        _changeToFormProbe("PlanarCustomStateCutsProbe", "CustomStateProbe", "PlanarCutsForm",
                            dict(probeName=None, probeAfter=None), propsPlanarCutsForm),
        _changeToFormProbe("PlanarRadiationFieldCutsProbe", "RadiationFieldProbe", "PlanarCutsForm",
                            dict(probeName=None, writeWavelengthGrid=None), propsPlanarCutsForm),
        # ParallelProjectionForm
        _changeToFormProbe("ProjectedMediaDensityProbe", "DensityProbe", "ParallelProjectionForm",
                            dict(probeName=None, probeAfter=None), propsParallelProjectionForm),
        # AllSkyProjectionForm
        _changeToFormProbe("OpticalDepthMapProbe", "OpacityProbe", "AllSkyProjectionForm",
                            dict(probeName=None, wavelength=None, probeAfter=None), propsAllSkyProjectionForm),

        # SKIRT update (aug 2022): revise dynamic medium state concepts; rename iterateMediumState property
        _changeScalarPropertyName("MonteCarloSimulation", "iterateMediumState", "iteratePrimaryEmission"),

        # SKIRT update (sep 2022): allow specifying characteristic wavelengths for file/list border wavelength grid
        _changeBooleanToEnumeration("FileBorderWavelengthGrid", "log", "characteristic", "Linear", "Logarithmic"),
        _changeBooleanToEnumeration("ListBorderWavelengthGrid", "log", "characteristic", "Linear", "Logarithmic"),

        # SKIRT update (feb 2024): all Mesh classes are now movable; replace type="MoveableMesh" by type="Mesh"
        _changeScalarPropertyValue("meshX", "type", "MoveableMesh", "Mesh"),
        _changeScalarPropertyValue("meshY", "type", "MoveableMesh", "Mesh"),
        _changeScalarPropertyValue("meshZ", "type", "MoveableMesh", "Mesh"),

        # SKIRT update (sep 2025): OpacityProbe expects compound wavelengthGrid instead of scalar wavelength
        _replaceWavelengthByGrid("OpacityProbe"),

        # SKIRT 10 update (oct 2026): remove FullInstrument; replace it by an SEDInstrument and a FrameInstrument
        _replaceFullInstrument(),

        # SKIRT 10 update (oct 2026): rename Lyman-alpha simulation mode and options for general resonant scattering
        _changeScalarPropertyValue("MonteCarloSimulation", "simulationMode",
                                   "LyaExtinctionOnly", "ResonanceExtinction"),
        _changeCompoundPropertyName("MediumSystem", "lyaOptions", "resonanceOptions"),
        _changeCompoundPropertyBaseType("MediumSystem", "resonanceOptions", "LyaOptions", "ResonanceOptions"),
        _changeScalarPropertyName("LyaOptions", "lyaAccelerationScheme", "accelerationScheme"),
        _changeScalarPropertyName("LyaOptions", "lyaAccelerationStrength", "accelerationStrength"),
        _changeTypeName("LyaOptions", "ResonanceOptions"),

        # SKIRT 10 update (oct 2026): move the default instrument wavelength grid into a new wavelength grid pool
        _moveDefaultWavelengthGridToPool(),

        # SKIRT 10 update (oct 2026): replace PolicyTreeSpatialGrid by a binary tree or octtree grid with a list of
        # policies, and FileTreeSpatialGrid by an octtree grid with a topology policy
        _replacePolicyTreeGrid(),
        _replaceFileTreeGrid(),

        # SKIRT 10 update (oct 2026): a material mix or family requests all its imported quantities, including the
        # temperature and the metallicity; remove the corresponding options from imported media and geometries,
        # and replace the material mix family property of imported media by a material mix property that holds a
        # material mix or a material mix family
        *[ _removeScalarProperty(typeName, propName) for typeName in _importedMediumTypes + _importedGeometryTypes
                                                     for propName in ("importMetallicity", "importTemperature",
                                                                      "maxTemperature") ],
        *[ _replaceMaterialMixFamily(typeName) for typeName in _importedMediumTypes ],
        *[ _removeScalarProperty(typeName, "importVariableMixParams") for typeName in _importedMediumTypes ],
        *[ _changeCompoundPropertyBaseType(typeName, "materialMix", "MaterialMix", "MaterialMixProvider")
                                                     for typeName in _importedMediumTypes ],

        # SKIRT 10 update (oct 2026): replace the dust emission convergence criterion relative to the previous
        # iteration by new criteria, which receive their default values
        _removeScalarProperty("DustEmissionOptions", "maxFractionOfPrevious"),

        # SKIRT 10 update (nov 2026): the dynamic medium state recipes allow a fraction of the number of cells to not
        # converge instead of a number of cells; a zero number converts exactly, while a nonzero number is left in
        # place, so that SKIRT rejects the ski file until it has been replaced by hand (see _reportManualChanges)
        *[ _changeZeroScalarPropertyName(typeName, "maxNotConvergedCells", "maxFractionNotConvergedCells")
                                                     for typeName in _dynamicStateRecipeTypes ],

        # SKIRT 10 update (nov 2026): fix the spelling of the abundances property of the X-ray atomic gas mix
        _changeScalarPropertyName("XRayAtomicGasMix", "abundancies", "abundances"),
    ]

# the concrete dynamic medium state recipe types
_dynamicStateRecipeTypes = [ "ClearDensityRecipe", "LinearDustDestructionRecipe" ]

# --------- handling the uniform import of the medium state

# the concrete imported medium and imported geometry types
_importedMediumTypes = [ "ParticleMedium", "CellMedium", "VoronoiMeshMedium", "AdaptiveMeshMedium",
                         "SphericalCellMedium", "CylindricalCellMedium" ]
_importedGeometryTypes = [ name.replace("Medium", "Geometry") for name in _importedMediumTypes ]

# the material mixes that import the metallicity and/or the temperature since SKIRT 10, with the values used by default
# for each of these quantities in SKIRT 9, in that order, or None for a quantity that is not imported; the ElectronMix
# imports a temperature only if thermal dispersion is enabled, and the XRayIonicGasMixFamily has no default temperature
_mixesImportingTemperature = { "ElectronMix": (None, "1e4"),
                               "LyaNeutralHydrogenGasMix": (None, "1e4"),
                               "SpinFlipAbsorptionMix": (None, "1e4"),
                               "SpinFlipHydrogenGasMix": ("0.02", "1e4"),
                               "NonLTELineGasMix": (None, "1000"),
                               "DiffuseIonizedGasMix": ("0.02", "10000"),
                               "XRayIonicGasMixFamily": (None, "") }

# the other material mixes that do not represent dust
_otherNonDustMixes = [ "TrivialGasMix", "XRayAtomicGasMix", "XRayIonicGasMix" ]

# the material mixes, other than families, that import parameters in addition to a metallicity and a temperature
_mixesImportingParameters = [ "SpinFlipHydrogenGasMix", "NonLTELineGasMix", "DiffuseIonizedGasMix",
                              "FragmentDustMixDecorator" ]

# the columns that precede the mass or density in an import file for each type of imported medium or geometry, and the
# mass and density columns for each value of the massType property, named as expected by the convert_import_file command
_importPositionColumns = {
    "Particle": [ "x", "y", "z", "h" ],
    "Cell": [ "box xmin", "box ymin", "box zmin", "box xmax", "box ymax", "box zmax" ],
    "VoronoiMesh": [ "x", "y", "z" ],
    "AdaptiveMesh": [ ],
    "SphericalCell": [ "box rmin", "box thetamin", "box phimin", "box rmax", "box thetamax", "box phimax" ],
    "CylindricalCell": [ "box Rmin", "box phimin", "box zmin", "box Rmax", "box phimax", "box zmax" ] }
_importMassColumns = { "MassDensity": [ "mass density" ], "Mass": [ "mass" ],
                       "MassDensityAndMass": [ "mass density", "mass" ],
                       "NumberDensity": [ "number density" ], "Number": [ "number" ],
                       "NumberDensityAndNumber": [ "number density", "number" ] }

# return true if the specified attribute value represents true
def _isTrue(value):
    return value is not None and value.strip().lower() in ("true", "t", "yes", "y", "1")

## For an imported medium with the importVariableMixParams option enabled, replace the materialMixFamily property
# by a materialMix property of type MaterialMixProvider holding the same family, and remove any materialMix
# property; for other imported media, remove any materialMixFamily property.
def _replaceMaterialMixFamily(typeName):
    enabled = "@importVariableMixParams='true' or @importVariableMixParams='True' or @importVariableMixParams='1'"
    return ('''//{0}/materialMixFamily'''.format(typeName),
            '''
            <xsl:template match="//{0}[{1}]/materialMixFamily">
                <xsl:element name="materialMix">
                    <xsl:attribute name="type">
                        <xsl:value-of select="'MaterialMixProvider'"/>
                    </xsl:attribute>
                    <xsl:apply-templates select="node()"/>
                </xsl:element>
            </xsl:template>
            <xsl:template match="//{0}[{1}]/materialMix">
            </xsl:template>
            <xsl:template match="//{0}[not({1})]/materialMixFamily">
            </xsl:template>
            '''.format(typeName, enabled))

## Handle the import files whose columns change, for the imported media and geometries in the specified ski file. The
# function returns True if it changed the ski file, and False otherwise. It cannot convert the import files, because
# the ski file does not specify their directory. Instead, it logs a warning for each affected medium or geometry,
# followed by the commands that convert the import files.
#
# The function inspects only the imported media and geometries in the SKIRT 9 format, and must therefore be called
# before the other upgrades. This format is recognized by the options removed by the upgrade, or if these are omitted
# from the ski file, by the base type of the material mix, or by the presence of a material mix family.
#
# In SKIRT 9, the mass or density of a dust medium or an imported geometry is multiplied by an imported metallicity,
# and set to zero above a maximum temperature. An import file for which this happens must always be converted. SKIRT
# would read the original file without complaint, and use the wrong mass. To avoid this, the function changes the name
# of the import file in the ski file to the name of the converted file, so that SKIRT reports a missing file until it
# has been converted. The new name depends on the conversion, because other ski files may need another conversion of
# the same file.
#
# If the mass or density does not change, the file must be converted only if its columns are not in the order expected
# by SKIRT 10, or if a column required by the material mix is missing. SKIRT finds the columns by name if the file
# header names each expected column, so that many of these files can be used unchanged. In this case, the function does
# not change the name of the import file. It does not log a warning if the expected columns are the same as before,
# except for any superfluous columns at the end. This includes the media and geometries that import neither a
# metallicity nor a temperature, if the material mix does not require them.
def _upgradeImportFiles(ski, inpath):
    location = "{}/{}".format(inpath.parent.name, inpath.name)
    oligochromatic = len(ski.getElements("//MonteCarloSimulation[starts-with(@simulationMode,'Oligo')]")) > 0
    changed = False
    commands = {}  # the command for each converted file, using the filename as key

    for elem in ski.getElements(" | ".join("//" + name for name in _importedMediumTypes + _importedGeometryTypes)):
        if elem.get("importMetallicity") is None and elem.get("importTemperature") is None \
                        and not elem.xpath("materialMix[@type='MaterialMix'] | materialMixFamily"): continue
        filename = elem.get("filename", "")
        useColumns = elem.get("useColumns", "").strip()

        # get the material mix or family for a medium, looking inside a decorator that forwards the requested columns
        hasFamily = _isTrue(elem.get("importVariableMixParams"))
        mixes = elem.xpath("materialMixFamily/*" if hasFamily else "materialMix/*")
        while mixes and mixes[0].tag == "AbsorptionOnlyMaterialMixDecorator":
            mixes = mixes[0].xpath("materialMix/*")
        mix = mixes[0].tag if mixes else ""

        # get the default metallicity and temperature for the quantities imported since SKIRT 10
        defaults = {}
        hasDispersion = mix != "ElectronMix" or \
                        (_isTrue(mixes[0].get("includeThermalDispersion")) and not oligochromatic)
        if mix in _mixesImportingTemperature and hasDispersion:
            for column, option, value in zip("ZT", ("defaultMetallicity", "defaultTemperature"),
                                             _mixesImportingTemperature[mix]):
                if value is not None: defaults[column] = (mixes[0].get(option, "").split() or [value])[0]

        # get the columns up to and including the magnetic field, in the order expected by SKIRT 9 and by SKIRT 10
        kind = elem.tag.replace("Medium", "").replace("Geometry", "")
        importsZ = _isTrue(elem.get("importMetallicity"))
        importsT = _isTrue(elem.get("importTemperature"))
        importsV = _isTrue(elem.get("importVelocity")) and not oligochromatic
        importsB = _isTrue(elem.get("importMagneticField"))
        components = { "SphericalCell": ("r", "theta", "phi"), "CylindricalCell": ("R", "phi", "z") }.get(kind)
        ZT = (["Z"] if importsZ else []) + (["T"] if importsT else [])
        vB = []
        if importsV: vB += [ "velocity " + c for c in components ] if components else [ "vx", "vy", "vz" ]
        if importsB: vB += [ "magnetic field " + c for c in components ] if components else [ "Bx", "By", "Bz" ]
        position = _importPositionColumns[kind]
        mass = _importMassColumns[elem.get("massType", "Mass" if kind == "Particle" else "MassDensity")]
        oldColumns = position + mass + ZT + vB
        newColumns = position + mass + vB + list(defaults)

        # determine whether the mass or density changes
        isDust = mix not in _mixesImportingTemperature and mix not in _otherNonDustMixes
        maxTemperature = float((elem.get("maxTemperature", "").split() or ["0"])[0]) if importsT else 0.
        maxTemperatureText = "{:.10g}".format(maxTemperature)
        if isDust and (importsZ or maxTemperature > 0):
            effects = (["multiplied by the imported metallicity"] if importsZ else []) + \
                      (["set to zero above {} K".format(maxTemperatureText)] if maxTemperature > 0 else [])
            suffix = ("_metals" if importsZ else "") + \
                     ("_below_{}K".format(maxTemperatureText) if maxTemperature > 0 else "")
            convertedName = _addToFilename(filename, suffix)
            message = "The mass or density in the import file '{}' of the {} in {} is no longer {}; convert the " \
                      "import file with the command listed below; the ski file now refers to the converted file '{}'" \
                      .format(filename, elem.tag, location, " or ".join(effects), convertedName)
            newColumns = position + [ name + "*Z" if importsZ else name for name in mass ] + vB
            if useColumns:
                oldColumns = [ "<names of the columns in the order of the file>" ]
                if useColumns not in ("*", "*0"): message += "; after the conversion, clear the useColumns option"
            elem.set("filename", convertedName)
            changed = True

        # otherwise, skip the import file if its columns do not change, except for superfluous columns at the end,
        # which are ignored, or if SKIRT 9 already locates all expected columns by name
        else:
            hasParameters = hasFamily or mix in _mixesImportingParameters
            missing = [ column for column in defaults if column not in oldColumns ]
            if newColumns == (oldColumns if hasParameters else oldColumns[:len(newColumns)]): continue
            if useColumns in ("*", "*0") and not missing: continue

            # report the change
            names = dict(Z="metallicity", T="temperature")
            vBnames = (["velocity"] if importsV else []) + (["magnetic field"] if importsB else [])
            message = "The columns after the mass or density in the import file '{}' of the {} in {} change from " \
                      "({}) to ({}), followed by any other material mix parameters; " \
                      .format(filename, elem.tag, location,
                              ", ".join([ names[column] for column in ZT ] + vBnames) or "none",
                              ", ".join(vBnames + [ names[column] for column in defaults ]) or "none")
            if useColumns:
                logging.warning(message + "adjust the import file or the useColumns option")
                continue
            if missing:
                hasDefaults = all(defaults[column] for column in missing)
                message += "convert the import file with the command listed below, which adds a column with {} {}, " \
                           "and adjust the filename in the ski file" \
                           .format("the default" if hasDefaults else "a constant",
                                   " and ".join(names[column] for column in missing))
            else:
                message += "unless the file header names each expected column, convert the import file with the " \
                           "command listed below, and adjust the filename in the ski file"
            suffix = "_dust" if isDust else "_electrons" if mix == "ElectronMix" else "_gas"
            convertedName = _addToFilename(filename, suffix)
            newColumns = [ "{}={}".format(column, defaults[column] or "<temperature in K>") if column in missing
                           else column for column in newColumns ]
            maxTemperature = 0.

        # log the message
        logging.warning(message)

        # construct the command, using another name for the converted file if this name is used by another conversion;
        # this does not happen for a changed mass or density, because the name describes the conversion
        command = 'pts convert_import_file "{}" "{}" "{}" "{}"' + \
                  (" --maxTemperature {}".format(maxTemperatureText) if maxTemperature > 0 else "")
        def commandFor(name):
            return command.format(filename, name, ",".join(oldColumns), ",".join(newColumns))
        if elem.get("filename", "") == filename:
            number = 1
            while commands.get(convertedName, commandFor(convertedName)) != commandFor(convertedName):
                number += 1
                convertedName = _addToFilename(filename, suffix + str(number))
        commands.setdefault(convertedName, commandFor(convertedName))

    # list the commands
    if commands:
        logging.warning("Commands to convert the import files for {}, to be run in the directory of these files:"
                        .format(location))
        for command in commands.values(): logging.warning("  " + command)
    return changed

# return the specified filename with a string added before the filename extension, if there is one
def _addToFilename(filename, addition):
    match = re.fullmatch(r"(.*[^/])(\.[^./]*)", filename)
    return match[1] + addition + match[2] if match else filename + addition

## Log a warning for each change to the dynamic medium state recipes of the specified ski file that the upgrade cannot
# perform automatically, i.e. for each recipe that allows a nonzero number of cells to not converge.
def _reportManualChanges(ski, inpath):
    location = "{}/{}".format(inpath.parent.name, inpath.name)

    # dynamic medium state recipes that allow a nonzero number of cells to not converge
    for elem in ski.getElements(" | ".join("//" + name for name in _dynamicStateRecipeTypes)):
        count = elem.get("maxNotConvergedCells")
        if count is None: continue
        try:
            if float(count) == 0: continue
        except ValueError:
            pass
        logging.warning("The {} in {} allows {} cells to not converge; replace its maxNotConvergedCells property by "
                        "maxFractionNotConvergedCells, the fraction of the number of cells in the spatial grid that "
                        "is allowed to not converge".format(elem.tag, location, count.strip()))

# --------- handling the indices of custom state variables

# the material mixes that have custom state variables in SKIRT 9, with the number of positions by which the indices of
# these variables shift in SKIRT 10, i.e. one if the mix stores a temperature and two if it also stores a metallicity;
# mixes that store a temperature but have no custom state variables in SKIRT 9 do not matter here
_customStateIndexShifts = { "FragmentDustMixDecorator": 0,
                            "NonLTELineGasMix": 1,
                            "SpinFlipHydrogenGasMix": 2,
                            "DiffuseIonizedGasMix": 2 }

## Replace the indices property of each custom state probe in the specified ski file by the variables property, and
# adjust the indices to the SKIRT 10 numbering of the custom state variables. The function returns True if it changed
# the ski file, and False otherwise. It must be called after the other upgrades, because it relies on the current types
# and properties of the probes and media.
#
# In SKIRT 9, the metallicity and the temperature stored by a material mix are standard state variables, which are not
# numbered. In SKIRT 10, they are the first custom state variables of the mix, in that order, so that the indices of
# all other custom state variables of the mix increase by one or two, while their relative order does not change.
# Adding this shift to each index and to both ends of each index range thus selects the same variables as before.
# Because only a ski file with the SKIRT 9 numbering has the indices property, the shift is never applied twice.
#
# A custom state probe uses the same indices for all media. If the media with custom state variables require a
# different shift, there are no indices that select the same variables as before. In that case, the function logs a
# warning and leaves the indices property in place, so that SKIRT rejects the ski file until it has been replaced by
# hand.
#
# An empty string, or a missing property, selects all custom state variables. The function preserves this selection,
# which now includes the metallicity and the temperature, and logs a warning, because the additional values at the start
# shift the other columns in the output. A SKIRT 9 probe without the indices property cannot be distinguished from a
# SKIRT 10 probe without the variables property. The function therefore adds an empty variables property if it logs a
# warning for such a probe, so that it does not repeat the warning when the ski file is upgraded again.
def _upgradeCustomStateIndices(ski, inpath):
    probes = ski.getElements("//CustomStateProbe[@indices or not(@variables)]")
    if not probes: return False
    location = "{}/{}".format(inpath.parent.name, inpath.name)

    # get the shift for each material mix that occurs in the media, including the mixes inside a decorator
    mixNames = { elem.tag for elem in ski.getElements("//MediumSystem/media/*/materialMix//*") }
    shifts = { name: shift for name, shift in _customStateIndexShifts.items() if name in mixNames }
    shift = max(shifts.values(), default=0)

    # if the media require a different shift, report the probes that select variables by index
    selecting = [ elem for elem in probes if elem.get("indices", "").strip() ]
    ambiguous = len(set(shifts.values())) > 1
    if ambiguous and selecting:
        logging.warning("The indices of the custom state probes in {} cannot be adjusted automatically: since "
                        "SKIRT 10, a material mix stores its metallicity and temperature as its first custom state "
                        "variables, so that the indices of its other variables increase by {}; replace the indices "
                        "property of these probes by the variables property, preferably selecting the variables by "
                        "name: {}"
                        .format(location, " and by ".join("{} for the {}".format(number, name)
                                                          for name, number in shifts.items()),
                                ", ".join("{} ('{}')".format(elem.get("probeName", ""), elem.get("indices"))
                                          for elem in selecting)))

    # if the indices change, explain why
    elif shift and selecting:
        first = "variable of the {} is the temperature" if shift == 1 \
                else "variables of the {} are the metallicity and the temperature"
        logging.info("The indices of the custom state variables in {} increase by {}: since SKIRT 10, the first custom "
                     "state {}; the custom state probes select the same variables as before"
                     .format(location, shift, first.format(" and the ".join(shifts))))

    # report the probes that include the metallicity and/or the temperature because they output all variables
    if shift and len(selecting) < len(probes):
        names = { 1: "temperature", 2: "metallicity and the temperature" }
        additions = [ "the {} for the {}".format(names[number], name) for name, number in shifts.items() if number ]
        logging.warning("The output of the custom state probes in {} that select all variables starts with {}, so that "
                        "all other columns (or frames) shift compared to SKIRT 9; adjust any scripts that use the "
                        "position of these columns, or select variables by name in the variables property of: {}"
                        .format(location, " and ".join(additions),
                                ", ".join(elem.get("probeName", "") for elem in probes if elem not in selecting)))

    # function to add the shift to the index or to both ends of the index range in a segment of the indices string;
    # any other segment is ignored by SKIRT and remains unchanged
    def shifted(segment):
        if not re.fullmatch(r"\s*\d+\s*(-\s*\d+\s*)?", segment): return segment
        return re.sub(r"\d+", lambda match: str(int(match.group()) + shift), segment)

    # replace the property for each probe, preserving the order of the attributes
    changed = False
    for elem in probes:
        if ambiguous and elem in selecting: continue
        if elem.get("indices") is None:
            if shift:
                elem.set("variables", "")
                changed = True
            continue
        indices = elem.get("indices")
        variables = ",".join(shifted(segment) for segment in indices.split(","))
        if variables != indices:
            logging.info("  {}: indices '{}' --> variables '{}'".format(elem.get("probeName", ""), indices, variables))
        attributes = [ ("variables", variables) if name == "indices" else (name, value)
                       for name, value in elem.attrib.items() ]
        elem.attrib.clear()
        for name, value in attributes: elem.set(name, value)
        changed = True
    return changed

# --------- handling probe to form-probe updates

# Replace the given old probe by the given new probe with the given nested form;
# probeProps and formProps are dictionaries listing the scalar properties for the new probe and form;
# the value for each property in the dictionaries can be:
#  - a string that does not start with "/": this literal value is used,
#  - a string that starts with "/": the property is copied from the element at the specified path,
#  - None: the value is copied from the old probe;
# any compound properties of the old probe are copied into the form.
def _changeToFormProbe(oldProbeName, probeName, formName, probeProps, formProps):
    # create a list of templates for the probe and form properties
    def constructPropsString(props):
        propsString = ""
        for name, value in props.items():
            if value is None:
                value = "@{0}".format(name)
            elif value.startswith("/"):
                value = value+"/@{0}".format(name)
            else:
                value= "'{0}'".format(value)
            propsString += '''<xsl:attribute name="{0}"> <xsl:value-of select="{1}"/> </xsl:attribute>
                           '''.format(name, value)
        return propsString
    probePropsString = constructPropsString(probeProps)
    formPropsString = constructPropsString(formProps)
    # create the full template
    return ('''//{0}'''.format(oldProbeName),
            '''
            <xsl:template match="//{0}">
                <xsl:element name="{1}">
                    {3}
                    <xsl:element name="form">
                        <xsl:attribute name="type">
                            <xsl:value-of select="'Form'"/>
                        </xsl:attribute>
                        <xsl:element name="{2}">
                            {4}
                            <xsl:apply-templates select="node()"/>
                        </xsl:element>
                    </xsl:element>
                </xsl:element>
            </xsl:template>
            '''.format(oldProbeName, probeName, formName, probePropsString, formPropsString))

# --------- handling specific (non-generic) updates

# Replace simulation mode "LyaWithDustExtinction" with "LyaExtinctionOnly"
def _adjustLyaExtinctionMode():
    return ('''//MonteCarloSimulation[@simulationMode='LyaWithDustExtinction']''',
            '''
            <xsl:template match="//MonteCarloSimulation/@simulationMode">
                <xsl:attribute name="simulationMode">
                    <xsl:value-of select="'LyaExtinctionOnly'"/>
                </xsl:attribute>
            </xsl:template>
            ''')

# Replace simulation mode "DustEmissionWithSelfAbsorption" with "DustEmission"
# and add iterateSecondaryEmission="true"
def _adjustDustSelfAbsorptionMode():
    return ('''//MonteCarloSimulation[@simulationMode='DustEmissionWithSelfAbsorption']''',
            '''
            <xsl:template match="//MonteCarloSimulation">
                <xsl:element name="MonteCarloSimulation">
                    <xsl:apply-templates select="@*"/>
                    <xsl:attribute name="simulationMode">
                        <xsl:value-of select="'DustEmission'"/>
                    </xsl:attribute>
                    <xsl:attribute name="iterateSecondaryEmission">
                        <xsl:value-of select="'true'"/>
                    </xsl:attribute>
                    <xsl:apply-templates select="node()"/>
                </xsl:element>
            </xsl:template>
            ''')

# Add a new MediumSystem options section of the given type if a given type/property exists
def _addMediumSystemOptions(optionsTypeName, oldTypeName, oldPropName=None):
    optionsPropName = optionsTypeName[0].lower() + optionsTypeName[1:]
    condition = "{0}" if oldPropName is None else "{0}/@{1}"
    condition = "boolean(//{0}) and not(//{1})".format(condition, optionsTypeName)
    return (condition.format(oldTypeName, oldPropName),
            '''
            <xsl:template match="//MediumSystem">
                <xsl:element name="MediumSystem">
                    <xsl:apply-templates select="@*"/>
                        <{0} type="{1}">
                            <{1}/>
                        </{0}>
                    <xsl:apply-templates select="node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(optionsPropName, optionsTypeName))

# replace scalar wavelength property by compound wavelengthGrid property
def _replaceWavelengthByGrid(typeName):
    return ('''//{0}[@wavelength]'''.format(typeName),
            '''
            <xsl:template match="//{0}[@wavelength]">
                <xsl:element name="{0}">
                    <xsl:apply-templates select="@*[(local-name() != 'wavelength')]"/>
                    <wavelengthGrid type="WavelengthGrid">
                        <ListWavelengthGrid>
                            <xsl:attribute name="wavelengths">
                                <xsl:value-of select="@wavelength"/>
                            </xsl:attribute>
                        </ListWavelengthGrid>
                    </wavelengthGrid>
                    <xsl:apply-templates select="node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(typeName))

# Replace each FullInstrument by an SEDInstrument followed by a FrameInstrument with the same name and line of sight;
# because they have the same line of sight, the two instruments receive the same peel-off photon packets. The
# SEDInstrument receives all properties except for the frame properties and has no aperture, like the SED recorded by
# the FullInstrument. Both instruments receive a copy of the instrument-specific wavelength grid, if any.
def _replaceFullInstrument():
    frameProps = ["fieldOfViewX", "numPixelsX", "centerX", "fieldOfViewY", "numPixelsY", "centerY"]
    notFrameProp = " and ".join("local-name() != '{0}'".format(prop) for prop in frameProps)
    return ('''//FullInstrument''',
            '''
            <xsl:template match="//FullInstrument">
                <xsl:element name="SEDInstrument">
                    <xsl:apply-templates select="@*[{0}]"/>
                    <xsl:apply-templates select="node()"/>
                </xsl:element>
                <xsl:element name="FrameInstrument">
                    <xsl:apply-templates select="@*|node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(notFrameProp))

# Move the default instrument wavelength grid, if any, from the instrument system into a new wavelength grid pool
# placed just before the instrument system, as a named grid called "default" that is also designated as the default
# grid of the pool, so that the instruments and probes relying on the default grid keep using the same grid.
def _moveDefaultWavelengthGridToPool():
    return ('''//MonteCarloSimulation/instrumentSystem/InstrumentSystem/defaultWavelengthGrid''',
            '''
            <xsl:template match="//MonteCarloSimulation/instrumentSystem[InstrumentSystem/defaultWavelengthGrid]">
                <wavelengthGridPool type="WavelengthGridPool">
                    <WavelengthGridPool defaultGridName="default">
                        <wavelengthGrids type="NamedWavelengthGrid">
                            <NamedWavelengthGrid name="default">
                                <wavelengthGrid type="WavelengthGrid">
                                    <xsl:apply-templates select="InstrumentSystem/defaultWavelengthGrid/*"/>
                                </wavelengthGrid>
                            </NamedWavelengthGrid>
                        </wavelengthGrids>
                    </WavelengthGridPool>
                </wavelengthGridPool>
                <xsl:copy>
                    <xsl:apply-templates select="@*|node()"/>
                </xsl:copy>
            </xsl:template>
            <xsl:template match="//InstrumentSystem/defaultWavelengthGrid">
            </xsl:template>
            ''')

# Replace a PolicyTreeSpatialGrid by an OctTreeSpatialGrid or BinTreeSpatialGrid, depending on the configured tree
# type, with a list of policies replacing the old policy. The minimum and maximum levels move from the policy to the
# grid. The old policy can be a DensityTreePolicy (the default if the grid has no policy element), a
# NestedDensityTreePolicy, or a SiteListTreePolicy.
#
# Each criterion of a DensityTreePolicy that is enabled (nonzero, taking into account the default values) and that
# applies to a material type present in the simulation becomes a separate policy in the grid's policy list, in the
# order in which the old policy evaluated them: a DensityTreePolicy for the dust, electron, and gas fractions, an
# OpticalDepthTreePolicy for the dust optical depth, and a DispersionTreePolicy for the dust density dispersion. The
# old policy ignored criteria for material types that are not present in the simulation, while the new policies report
# an error for them. A material type is present if the ski file has a material mix (or mix family) of that type; the
# type is derived from the name of the mix. An imported medium uses either its material mix or its mix family, depending
# on the importVariableMixParams option, so that the other one is ignored if the ski file has both. A medium for which
# the mix or mix family is omitted uses the default one, which represents dust.
#
# A NestedDensityTreePolicy contributes the policies for its own criteria, as for a DensityTreePolicy, followed by
# those for the criteria of its inner policy, each wrapped in a BoxTreePolicy for the inner box (recursively, for a
# nested inner policy). The grid gets the minimum level of the outer policy and the largest of the maximum levels.
# The other levels of the policies are lost, because the new policies have no levels of their own. Also, the criteria
# of the outer policy now apply inside the box as well: the new grid subdivides a node as soon as one of its policies
# asks for it, while the old policy used only the inner criteria inside the box.
#
# A SiteListTreePolicy keeps its number of extra levels; without a file name, it uses the sites of the first medium
# offering a site list, as before.
def _replacePolicyTreeGrid():
    hasFamily = "(@importVariableMixParams='true' or @importVariableMixParams='True' or @importVariableMixParams='1')"
    unused = "ancestor-or-self::materialMix[parent::*[{0}]] or ancestor-or-self::materialMixFamily[parent::*[not{0}]]" \
             .format(hasFamily)
    mix = "//*[@type='MaterialMix' or @type='MaterialMixFamily'][not({})]/*".format(unused)
    omitted = "//MediumSystem/media/*[({0} and not(materialMixFamily/*)) or (not{0} and not(materialMix/*))]" \
              .format(hasFamily)
    dust = "(boolean({}[contains(local-name(),'DustMix')]) or boolean({}))".format(mix, omitted)
    electrons = "boolean({}[local-name()='ElectronMix'])".format(mix)
    gas = "boolean({}[contains(local-name(),'GasMix') or local-name()='SpinFlipAbsorptionMix'])".format(mix)

    # condition for a criterion attribute that is enabled: it is nonzero, or it is missing and its default is nonzero
    def enabled(attribute, defaultIsNonzero):
        nonzero = "translate($policy/@{0},'0.+-eE','') != ''".format(attribute)
        return "(not($policy/@{0}) or {1})".format(attribute, nonzero) if defaultIsNonzero \
            else "($policy/@{0} and {1})".format(attribute, nonzero)

    # value of a criterion attribute, or its default value if it is missing
    def value(attribute, default):
        return '''<xsl:choose>
                    <xsl:when test="$policy/@{0}"><xsl:value-of select="$policy/@{0}"/></xsl:when>
                    <xsl:otherwise>{1}</xsl:otherwise>
                  </xsl:choose>'''.format(attribute, default)

    # statement that outputs the criterion given as an XSLT fragment, wrapped in a BoxTreePolicy for each of the boxes
    def criterion(fragment):
        return '''<xsl:call-template name="boxes">
                    <xsl:with-param name="boxes" select="$boxes"/>
                    <xsl:with-param name="criterion">{}
                    </xsl:with-param>
                  </xsl:call-template>'''.format(fragment)

    return ('''//PolicyTreeSpatialGrid''',
            '''
            <xsl:template match="//PolicyTreeSpatialGrid">
                <xsl:variable name="policy" select="policy/*"/>
                <xsl:variable name="bin" select="@treeType='BinTree'"/>
                <xsl:variable name="gridType">
                    <xsl:choose>
                        <xsl:when test="$bin">BinTreeSpatialGrid</xsl:when>
                        <xsl:otherwise>OctTreeSpatialGrid</xsl:otherwise>
                    </xsl:choose>
                </xsl:variable>
                <xsl:element name="{{$gridType}}">
                    <xsl:apply-templates select="@*[local-name() != 'treeType']"/>
                    <xsl:copy-of select="$policy/@minLevel"/>
                    <xsl:choose>
                        <xsl:when test="local-name($policy)='NestedDensityTreePolicy'">
                            <!-- the largest maximum level of the outer and inner policies, taking into account the
                                 default value for a policy without a maximum level or a missing inner policy -->
                            <xsl:variable name="all" select="$policy/descendant-or-self::*[
                                    local-name()='DensityTreePolicy' or local-name()='NestedDensityTreePolicy']"/>
                            <xsl:variable name="default">
                                <xsl:choose>
                                    <xsl:when test="$bin">21</xsl:when>
                                    <xsl:otherwise>7</xsl:otherwise>
                                </xsl:choose>
                            </xsl:variable>
                            <xsl:variable name="explicit">
                                <xsl:for-each select="$all/@maxLevel">
                                    <xsl:sort select="." data-type="number" order="descending"/>
                                    <xsl:if test="position()=1"><xsl:value-of select="."/></xsl:if>
                                </xsl:for-each>
                            </xsl:variable>
                            <xsl:attribute name="maxLevel">
                                <xsl:choose>
                                    <xsl:when test="($all[not(@maxLevel)] or $all[not(innerPolicy/*)][
                                                        local-name()='NestedDensityTreePolicy'])
                                                    and not(number($explicit) >= number($default))">
                                        <xsl:value-of select="$default"/>
                                    </xsl:when>
                                    <xsl:otherwise><xsl:value-of select="$explicit"/></xsl:otherwise>
                                </xsl:choose>
                            </xsl:attribute>
                        </xsl:when>
                        <xsl:otherwise>
                            <xsl:copy-of select="$policy/@maxLevel"/>
                        </xsl:otherwise>
                    </xsl:choose>
                    <policies type="TreePolicy">
                        <xsl:choose>
                            <xsl:when test="local-name($policy)='SiteListTreePolicy'">
                                <SiteListTreePolicy>
                                    <xsl:copy-of select="$policy/@numExtraLevels"/>
                                </SiteListTreePolicy>
                            </xsl:when>
                            <xsl:otherwise>
                                <xsl:call-template name="criteria">
                                    <xsl:with-param name="policy" select="$policy"/>
                                    <xsl:with-param name="boxes" select="/.."/>
                                </xsl:call-template>
                            </xsl:otherwise>
                        </xsl:choose>
                    </policies>
                </xsl:element>
            </xsl:template>

            <!-- outputs the policies for the criteria of the given DensityTreePolicy or NestedDensityTreePolicy
                 (or of the default DensityTreePolicy if the node set is empty), each wrapped in a BoxTreePolicy for
                 the inner box of each of the given NestedDensityTreePolicy elements, outermost first -->
            <xsl:template name="criteria">
                <xsl:param name="policy"/>
                <xsl:param name="boxes"/>
                <xsl:if test="{dust} and {dustFraction}">
                    {dustFractionCriterion}
                </xsl:if>
                <xsl:if test="{dust} and {dustOpticalDepth}">
                    {dustOpticalDepthCriterion}
                </xsl:if>
                <xsl:if test="{dust} and {dustDispersion}">
                    {dustDispersionCriterion}
                </xsl:if>
                <xsl:if test="{electrons} and {electronFraction}">
                    {electronFractionCriterion}
                </xsl:if>
                <xsl:if test="{gas} and {gasFraction}">
                    {gasFractionCriterion}
                </xsl:if>
                <xsl:if test="local-name($policy)='NestedDensityTreePolicy'">
                    <xsl:call-template name="criteria">
                        <xsl:with-param name="policy" select="$policy/innerPolicy/*"/>
                        <xsl:with-param name="boxes" select="$boxes | $policy"/>
                    </xsl:call-template>
                </xsl:if>
            </xsl:template>

            <!-- outputs the given criterion, wrapped in a BoxTreePolicy for the inner box of each of the given
                 NestedDensityTreePolicy elements, outermost first -->
            <xsl:template name="boxes">
                <xsl:param name="boxes"/>
                <xsl:param name="criterion"/>
                <xsl:choose>
                    <xsl:when test="$boxes">
                        <BoxTreePolicy minX="{{$boxes[1]/@innerMinX}}" maxX="{{$boxes[1]/@innerMaxX}}"
                                       minY="{{$boxes[1]/@innerMinY}}" maxY="{{$boxes[1]/@innerMaxY}}"
                                       minZ="{{$boxes[1]/@innerMinZ}}" maxZ="{{$boxes[1]/@innerMaxZ}}">
                            <policy type="TreePolicy">
                                <xsl:call-template name="boxes">
                                    <xsl:with-param name="boxes" select="$boxes[position() > 1]"/>
                                    <xsl:with-param name="criterion" select="$criterion"/>
                                </xsl:call-template>
                            </policy>
                        </BoxTreePolicy>
                    </xsl:when>
                    <xsl:otherwise>
                        <xsl:copy-of select="$criterion"/>
                    </xsl:otherwise>
                </xsl:choose>
            </xsl:template>
            '''.format(dust=dust, electrons=electrons, gas=gas,
                       dustFraction=enabled("maxDustFraction", True),
                       dustOpticalDepth=enabled("maxDustOpticalDepth", False),
                       dustDispersion=enabled("maxDustDensityDispersion", False),
                       electronFraction=enabled("maxElectronFraction", True),
                       gasFraction=enabled("maxGasFraction", True),
                       dustFractionCriterion=criterion('''
                            <DensityTreePolicy materialType="Dust">
                                <xsl:attribute name="maxFraction">{}</xsl:attribute>
                            </DensityTreePolicy>'''.format(value("maxDustFraction", "1e-6"))),
                       dustOpticalDepthCriterion=criterion('''
                            <OpticalDepthTreePolicy materialType="Dust">
                                <xsl:attribute name="maxOpticalDepth">
                                    <xsl:value-of select="$policy/@maxDustOpticalDepth"/>
                                </xsl:attribute>
                                <xsl:copy-of select="$policy/@wavelength"/>
                            </OpticalDepthTreePolicy>'''),
                       dustDispersionCriterion=criterion('''
                            <DispersionTreePolicy materialType="Dust">
                                <xsl:attribute name="maxDispersion">
                                    <xsl:value-of select="$policy/@maxDustDensityDispersion"/>
                                </xsl:attribute>
                            </DispersionTreePolicy>'''),
                       electronFractionCriterion=criterion('''
                            <DensityTreePolicy materialType="Electrons">
                                <xsl:attribute name="maxFraction">{}</xsl:attribute>
                            </DensityTreePolicy>'''.format(value("maxElectronFraction", "1e-6"))),
                       gasFractionCriterion=criterion('''
                            <DensityTreePolicy materialType="Gas">
                                <xsl:attribute name="maxFraction">{}</xsl:attribute>
                            </DensityTreePolicy>'''.format(value("maxGasFraction", "1e-6")))))

# Replace a FileTreeSpatialGrid by an OctTreeSpatialGrid with a TopologyTreePolicy for the same file. The ski file
# does not indicate whether the topology describes an octtree or a binary tree, so the upgrade assumes an octtree;
# for a binary tree, the TopologyTreePolicy reports an error, and the grid must be changed to a BinTreeSpatialGrid by
# hand. The minimum level is set to zero and the maximum level to the largest allowed value, so that the grid
# reproduces the recorded tree, whatever its depth.
def _replaceFileTreeGrid():
    return ('''//FileTreeSpatialGrid''',
            '''
            <xsl:template match="//FileTreeSpatialGrid">
                <OctTreeSpatialGrid>
                    <xsl:apply-templates select="@*[local-name() != 'filename']"/>
                    <xsl:attribute name="minLevel">0</xsl:attribute>
                    <xsl:attribute name="maxLevel">99</xsl:attribute>
                    <policies type="TreePolicy">
                        <TopologyTreePolicy filename="{@filename}"/>
                    </policies>
                </OctTreeSpatialGrid>
            </xsl:template>
            ''')

# --------- handling types

## Rename a given type.
def _changeTypeName(oldTypeName, newTypeName):
    return ('''//{0}'''.format(oldTypeName),
            '''
            <xsl:template match="//{0}">
                <xsl:element name="{1}">
                    <xsl:apply-templates select="@*|node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(oldTypeName, newTypeName))

# --------- handling scalar properties

## Add a scalar property to a given type.
def _addScalarProperty(typeName, propName, propStringValue):
    return ('''//{0}[not(@{1})]'''.format(typeName, propName),
            '''
            <xsl:template match="//{0}[not(@{1})]">
                <xsl:element name="{0}">
                    <xsl:apply-templates select="@*"/>
                    <xsl:attribute name="{1}">
                        <xsl:value-of select="{2}"/>
                    </xsl:attribute>
                    <xsl:apply-templates select="node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(typeName, propName, propStringValue))

## Remove a scalar property from a given type.
def _removeScalarProperty(typeName, oldPropName):
    return ('''//{0}/@{1}'''.format(typeName, oldPropName),
            '''
            <xsl:template match="//{0}/@{1}">
            </xsl:template>
            '''.format(typeName, oldPropName))

## Remove a scalar property with a value starting with a given string from a given type.
def _removeScalarPropertyWithValue(typeName, oldPropName, oldValue):
    return ('''//{0}[starts-with(@{1},'{2}')]'''.format(typeName, oldPropName, oldValue),
            '''
            <xsl:template match="//{0}[starts-with(@{1},'{2}')]/@{1}">
            </xsl:template>
            '''.format(typeName, oldPropName, oldValue))

## Change the name of a scalar property for a given type.
def _changeScalarPropertyName(typeName, oldPropName, newPropName):
    return ('''//{0}/@{1}'''.format(typeName, oldPropName),
            '''
            <xsl:template match="//{0}/@{1}">
                <xsl:attribute name="{2}">
                    <xsl:value-of select="."/>
                </xsl:attribute>
            </xsl:template>
            '''.format(typeName, oldPropName, newPropName))

## Change the name of a scalar property for a given type, if the property has a numerical value of zero.
def _changeZeroScalarPropertyName(typeName, oldPropName, newPropName):
    return ('''//{0}[number(@{1})=0]/@{1}'''.format(typeName, oldPropName),
            '''
            <xsl:template match="//{0}[number(@{1})=0]/@{1}">
                <xsl:attribute name="{2}">
                    <xsl:value-of select="."/>
                </xsl:attribute>
            </xsl:template>
            '''.format(typeName, oldPropName, newPropName))

## Change the value of a given scalar property for a given type.
def _changeScalarPropertyValue(typeName, propName, oldValue, newValue):
    return ('''//{0}[@{1}='{2}']'''.format(typeName, propName, oldValue),
            '''
            <xsl:template match="//{0}[@{1}='{2}']/@{1}">
                <xsl:attribute name="{1}">
                    <xsl:value-of select="'{3}'"/>
                </xsl:attribute>
            </xsl:template>
            '''.format(typeName, propName, oldValue, newValue))

## Change Boolean property to enumeration property.
def _changeBooleanToEnumeration(typeName, oldPropName, newPropName, newValueForFalse, newValueForTrue):
    return ('''//{0}/@{1}'''.format(typeName, oldPropName),
            '''
            <xsl:template match="//{0}/@{1}">
                <xsl:attribute name="{2}">
                    <xsl:choose>
                        <xsl:when test=" .='true' or .='True' or .='1' ">
                            <xsl:value-of select="'{4}'"/>
                        </xsl:when>
                        <xsl:otherwise>
                            <xsl:value-of select="'{3}'"/>
                        </xsl:otherwise>
                    </xsl:choose>
                </xsl:attribute>
            </xsl:template>
            '''.format(typeName, oldPropName, newPropName, newValueForFalse, newValueForTrue))

## Move a scalar property and its value from one type to another, optionally using
# a new property name on the target type (the target type is assumed to exist).
def _moveScalarProperty(oldTypeName, oldPropName, newTypeName, newPropName=None):
   return ('''//{0}/@{1}'''.format(oldTypeName, oldPropName),
           '''
           <xsl:template match="//{2}">
               <xsl:element name="{2}">
                   <xsl:apply-templates select="@*"/>
                   <xsl:attribute name="{3}">
                       <xsl:value-of select="//{0}/@{1}"/>
                   </xsl:attribute>
                   <xsl:apply-templates select="node()"/>
               </xsl:element>
           </xsl:template>
           <xsl:template match="//{0}/@{1}">
           </xsl:template>
           '''.format(oldTypeName, oldPropName, newTypeName,
                      oldPropName if newPropName is None else newPropName))

# --------- handling compound properties

## Change the name of a compound property for a given type.
def _changeCompoundPropertyName(typeName, oldPropName, newPropName):
    return ('''//{0}/{1}'''.format(typeName, oldPropName),
            '''
            <xsl:template match="//{0}/{1}">
                <xsl:element name="{2}">
                    <xsl:apply-templates select="@*|node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(typeName, oldPropName, newPropName))

## Change the base type of a compound property for a given type.
def _changeCompoundPropertyBaseType(typeName, propName, oldBaseType, newBaseType):
    return ('''//{0}/{1}[@type='{2}']'''.format(typeName, propName, oldBaseType),
            '''
            <xsl:template match="//{0}/{1}/@type">
                <xsl:attribute name="type">
                    <xsl:value-of select="'{2}'"/>
                </xsl:attribute>
            </xsl:template>
            '''.format(typeName, propName, newBaseType))

## Remove a compound property from a given type.
def _removeCompoundProperty(typeName, oldPropName):
    return ('''//{0}/{1}'''.format(typeName, oldPropName),
            '''
            <xsl:template match="//{0}/{1}">
            </xsl:template>
            '''.format(typeName, oldPropName))

## Copy a compound property and its value from one type to another
# (the target type is assumed to exist)
def _copyCompoundProperty(oldTypeName, oldPropName, newTypeName):
    return ('''//{0}/{1}'''.format(oldTypeName, oldPropName),
            '''
            <xsl:template match="//{2}">
                <xsl:element name="{2}">
                     <xsl:apply-templates select="@*"/>
                     <xsl:apply-templates select="//{0}/{1}"/>
                     <xsl:apply-templates select="node()"/>
                </xsl:element>
            </xsl:template>
            '''.format(oldTypeName, oldPropName, newTypeName))

# -----------------------------------------------------------------
