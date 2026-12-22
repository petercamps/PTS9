#!/usr/bin/env python
# -*- coding: utf8 -*-
# *****************************************************************
# **       PTS -- Python Toolkit for working with SKIRT          **
# **       © Astronomical Observatory, Ghent University          **
# *****************************************************************

## \package pts.simulation.text Handling SKIRT text input/output files
#
# This module offers functions for reading information from SKIRT text output files (including column text files,
# log file, convergence reports, and spatial grid plot files), for writing SKIRT text input files (column text
# files), and for converting SKIRT 9 import files to SKIRT 10.
#
# The functions that read an output file also accept the corresponding bundle in an HDF5 file, specified as a
# pts.utils.BundlePath instance or as a string with a bundle path (see the pts.utils.isBundlePath() function).
# They then return the same information as for the regular file. This requires the \c h5py package.
#

# -----------------------------------------------------------------

import logging
import re
import numpy as np
import pts.utils as ut
from .units import unit as smunit

# -----------------------------------------------------------------

## This function extracts a numeric value from a text file such as a SKIRT log file or a file produced by
# SKIRT's ConvergenceInfoProbe class. The value is returned as an astropy quantity with appropriate units,
# assuming that a valid unit string has been found in the text file.
#
# The file path is interpreted as described for the pts.utils.absPath() function. The path can also refer to an
# unstructured text file bundle in an HDF5 file, such as the bundle that holds the convergence report of a simulation
# with HDF5 output.
#
# The text line containing the value is located by the \em trigger (a text string that must occur on a line
# before the one containing the value) and the \em header (a text string that must occur on the line containing
# the field). In fact, the trigger can consist of multiple subtriggers, separated by forward slashes, that
# must be triggered in sequence before the function starts looking for the header.
# If no conforming line is found, the function raises an error.
#
# If the selected line has a section between parentheses at the end, this section (including parentheses) is removed.
# Then the line is split in segments on white space. If the last segment is a valid representation of a floating point
# number, this number is returned as a dimensionless quantity. Otherwise, the last two segments represent the value and
# the unit string, respectively. If there are problems converting these representations, the function raises an error.
#
# For example, the following call will return the total gridded dust mass from a spatial grid convergence file:
#
#     getQuantityFromFile("xxx_convergence.dat", "Dust/Total mass", "Gridded")
#
# and the following call will return the total metallic mass for the first particle medium from a log file:
#
#     getQuantityFromFile("xxx_log.txt", "ParticleMedium", "Total metallic mass")
#
def getQuantityFromFile(path, trigger, header):
    triggers = trigger.split("/")
    triggered = 0
    for line in _textLines(path):
        # select the line
        if triggered < len(triggers) and triggers[triggered] in line: triggered += 1
        elif triggered==len(triggers) and header in line:
            line = line.strip()
            # remove section between parentheses and/or trailing "."
            if line.endswith(')') or line.endswith(').'):
                line = line[:line.rfind('(')]
            if line.endswith('.'):
                line = line[:-1]
            segments = line.split()
            if len(segments) >= 2:
                try:
                    return float(segments[-1]) << smunit("")
                except ValueError: pass
                return float(segments[-2]) << smunit(segments[-1])

    raise ValueError("Quantity '{}' not found in text file".format(header))

## This helper function returns an iterable over the lines of the specified text file, or of the text held by the
# specified unstructured text file bundle.
def _textLines(path):
    if ut.isBundlePath(path):
        import pts.hdf5 as h5
        yield from h5.readTextBundle(str(path))["text"].splitlines()
    else:
        with open(ut.absPath(path)) as infile:
            yield from infile

# -----------------------------------------------------------------

## This function reads the header of a SKIRT column text file, and returns a list of the column descriptions,
# in order of occurrence. If the specified file does not have a column header in SKIRT format, the function
# returns an empty list. The file path is interpreted as described for the pts.utils.absPath() function.
# The path can also refer to a text column file bundle in an HDF5 file.
def getColumnDescriptions(path):
    return [ description for description, unit in _columnHeader(path) ]

## This function loads data from a SKIRT column text file, using the metadata in the file's header to assign
# appropriate units to each column, and optionally, to locate columns by name.
#
# \note The specified file \em must have a column header in SKIRT format, because the information in the header
# is used to determine the appropriate units for each column. If the file does not have a conforming column header,
# use the numpy.loadtxt() function directly.
#
# The file path is interpreted as described for the pts.utils.absPath() function. The path can also refer to a text
# column file bundle in an HDF5 file, which holds the same metadata.
#
# The columns to be loaded can be specified in one of the following ways:
#  - A sequence (list or tuple) of integers specifying zero-based column indices.
#  - A single string including a comma-separated list of one-based column indices and/or description fragments;
#    each fragment must be contained in exactly one column description in the file header.
#  - None or omitted: causes all columns to be loaded.
#
# The function always returns a list of astropy quantities, even if only one column has been loaded. The units for
# each item are derived from the metadata in the file header. If the file contains a single row, each item in the
# returned list is a scalar astropy quantity. Otherwise each item in the list is an astropy quantity array, and
# all arrays have the same length.
#
def loadColumns(path, columns=None):
    # get the column metadata and, for a bundle, the column data
    if ut.isBundlePath(path):
        header, bundleColumns = _readBundleColumns(path)
    else:
        header = _columnHeader(path)

    # construct a list of zero-based indices for columns to be loaded
    if columns is None:
        # None --> all columns
        usecols = list(range(len(header)))
    elif isinstance(columns, str):
        # single string --> comma-separated list of one-based column indices and/or description fragments
        usecols = []
        for col in columns.split(","):
            # string representing an integer -> one-based index
            if _representsInteger(col):
                col = int(col)
                if col<1 or col>len(header):
                    raise ValueError("one-based column index is out of range: {}".format(col))
                usecols.append(col-1)
            # other string --> match column description
            else:
                usecols.append(_indexForDescriptionInHeader(col, header))
    else:
        # sequence --> zero-based column indices
        usecols = []
        for col in columns:
            col = int(col)
            if col<0 or col>=len(header):
                raise ValueError("zero-based column index is out of range: {}".format(col))
            usecols.append(col)

    # load the data and assign units
    if ut.isBundlePath(path):
        data = [ bundleColumns[colindex] for colindex in usecols ]
    else:
        data = np.loadtxt(ut.absPath(path), usecols=usecols, ndmin=2, unpack=True)
    return [coldata << smunit(header[colindex][1]) for colindex, coldata in zip(usecols, data)]

## This helper function returns a list with a tuple (description, unit) for each column of the specified text column
# file or text column file bundle, in order of occurrence. The unit is the empty string for a column without a unit.
def _columnHeader(path):
    # get the column metadata from a bundle
    if ut.isBundlePath(path):
        return _readBundleColumns(path)[0]

    # parse the header of a regular file
    header = []
    with open(ut.absPath(path)) as infile:
        for line in infile:
            # skip empty lines
            line = line.strip()
            if len(line) > 0:
                # handle end-of-header
                if not line.startswith("#"): break;
                # remove hash character and skip non-column header lines
                line = line[1:].strip()
                if line.lower().startswith("column") and ":" in line:
                    # extract the description and the unit
                    colon = line.find(":")
                    if line.endswith(')'):
                        left = line.rfind("(")
                        description = line[colon+1:left].strip()
                        unit = line[left+1:-1].strip()
                    else:
                        description = line[colon+1:].strip()
                        unit = ""
                    # add the column metadata to the internal list
                    header.append( (description, unit) )
    return header

## This helper function reads the specified text column file bundle, and returns a tuple with a list of the column
# metadata, as described for the _columnHeader() function, and a list with an array of values for each column.
# For a bundle of another type, such as an unstructured text file bundle, it returns two empty lists, just as a
# regular text file without column information lines has no columns.
def _readBundleColumns(path):
    import pts.hdf5 as h5
    try:
        table = h5.readColumnBundle(str(path))
    except ut.UserError:
        if h5.inferBundleType(str(path)) not in ("columns", "amr"): return [], []
        raise
    header = [ (name, unit if unit is not None else "") for name, unit in zip(table["names"], table["units"]) ]
    return header, table["columns"]


## This helper function returns true is the specified value can be converted to an integer, and False otherwise.
def _representsInteger(value):
    try:
        int(value)
        return True
    except ValueError:
        return False

## This helper function searches the header metadata for a column with a description containing the specified string.
# If there is exactly one such column, the function returns its zero-based index. Otherwise, it raises an error.
def _indexForDescriptionInHeader(spec, header):
    count = 0
    result = -1
    for index,(description,unit) in enumerate(header):
        if spec.strip().lower() in description.lower():
            count += 1
            result = index

    if count == 0:
        raise ValueError("Column specification does not match header descriptions: {}".format(spec))
    if count > 1:
        raise ValueError("Column specification matches multiple header descriptions: {}".format(spec))
    return result

# -----------------------------------------------------------------

## This function loads the polylines from a spatial grid plot file produced by SKIRT, i.e. a file generated by
# a probe of the spatial grid with the data to plot the grid, and returns a tuple (points, moveto) with the
# following items:
#  - \em points: a two-dimensional numpy array with shape (numPoints, 2) or (numPoints, 3), listing the coordinates
#    of the consecutive points of all polylines, in the output length unit of the simulation. The plot file holds
#    two coordinates for each point if it represents the intersection of the grid with a coordinate plane, and three
#    coordinates if it describes the grid in three dimensions.
#  - \em moveto: a one-dimensional numpy array of Booleans with an item for each point: True for the first point
#    of a polyline, and False for a point that is connected to the preceding point.
#
# The file path is interpreted as described for the pts.utils.absPath() function. The path can also refer to a
# spatial grid plot file bundle in an HDF5 file. A regular plot file has a line with the coordinates of each point,
# separated by white space, and an empty line after each polyline. For an empty plot file, the function returns an
# array of points with shape (0, 0), or for a bundle, the shape of its empty dataset.
#
def loadGridPlot(path):
    # read a bundle
    if ut.isBundlePath(path):
        import pts.hdf5 as h5
        plot = h5.readGridPlotBundle(str(path))
        return plot["points"], plot["moveto"]

    # parse a regular file
    points = []
    moveto = []
    newPolyline = True
    with open(ut.absPath(path)) as infile:
        for line in infile:
            coords = line.split()
            if len(coords) == 0:
                newPolyline = True
            else:
                if len(points) > 0 and len(coords) != len(points[0]):
                    raise ValueError("Spatial grid plot file has points with {} and {} coordinates: {}" \
                                     .format(len(points[0]), len(coords), path))
                points.append([ float(coord) for coord in coords ])
                moveto.append(newPolyline)
                newPolyline = False
    if len(points) == 0: return np.zeros((0, 0)), np.zeros(0, dtype=bool)
    return np.array(points), np.array(moveto)

# -----------------------------------------------------------------

## This function writes data to a SKIRT column text file, generating the metadata in the file's header from the
# information provided to the function, and automatically converting the data to the specified units.
#
# The function expects the following arguments:
#  - \em path: the file path to the output file, interpreted as described for the pts.utils.absPath() function.
#  - \em quantities: a sequence of astropy quantity arrays of the same length, one for each column
#    (if the output has only a single row, each item in sequence is a scalar astropy quantity).
#  - \em units: a string containing a comma-separated list of valid SKIRT unit strings.
#  - \em descriptions: a string containing a comma-separated list of quantity descriptions.
#  - \em title: an optional title string written as the first line of the file; default is no title
#  - \em fmt: an optional format string; the default format is "%1.9e".
#
# The arguments must specify the same number of quantities, units, and descriptions. The units and descriptions
# will appear in the header of the output file. The quantities are converted to the requested units before being
# written to the file.
#
def saveColumns(path, quantities, units, descriptions, *, title=None, fmt="%1.9e"):

    # split descriptions and units into segments
    descriptions = [ s.strip() for s in descriptions.split(",") ]
    units = [ s.strip() for s in units.split(",") ]

    # verify length of input sequences
    if len(quantities) != len(units) or len(quantities) != len(descriptions):
        raise ValueError("Number of units or descriptions does not match number of quantities")

    # convert the quantities to the requested units
    quantities = [quantity.to(smunit(unit)) for quantity, unit in zip(quantities, units)]

    # open the file
    path = ut.absPath(path)
    with open(path, 'wt') as outfile:

        # write the header
        if title:
            outfile.write("# {}\n".format(title))
        for col, (description, unit) in enumerate(zip(descriptions, units)):
            outfile.write("# column {}: {} ({})\n".format(col+1, description, unit))

        # write the data
        np.savetxt(outfile, np.stack(quantities).T, fmt=fmt)

# -----------------------------------------------------------------
# the default unit for each kind of column in an import file, and the columns of each kind; the names and units are
# those expected by SKIRT for the columns that precede any other parameters requested by a material mix
_importColumnUnits = {
    "pc": [ "position x", "position y", "position z", "position R", "position r", "size h",
            "box xmin", "box ymin", "box zmin", "box xmax", "box ymax", "box zmax",
            "box Rmin", "box Rmax", "box rmin", "box rmax" ],
    "deg": [ "position phi", "position theta", "box phimin", "box phimax", "box thetamin", "box thetamax" ],
    "Msun": [ "mass" ], "Msun/pc3": [ "mass density" ], "1/cm3": [ "number density" ], "1": [ "number", "metallicity" ],
    "K": [ "temperature" ],
    "km/s": [ "velocity " + component for component in ("x", "y", "z", "R", "r", "phi", "theta") ],
    "uG": [ "magnetic field " + component for component in ("x", "y", "z", "R", "r", "phi", "theta") ] }
_importColumns = { name: unit for unit, names in _importColumnUnits.items() for name in names }

# the short names for some of these columns, which SKIRT recognizes as well
_importColumnAliases = { "x": "position x", "y": "position y", "z": "position z", "h": "size h",
                         "vx": "velocity x", "vy": "velocity y", "vz": "velocity z",
                         "Bx": "magnetic field x", "By": "magnetic field y", "Bz": "magnetic field z",
                         "Z": "metallicity", "T": "temperature" }

# the columns that hold the amount of material
_importMassColumns = ("mass", "mass density", "number", "number density")

## This function converts an import file for a medium or geometry from SKIRT 9 to SKIRT 10, or more generally,
# rearranges the columns of an import file. Specifically, it supports the following changes in SKIRT 10:
#  - The metallicity and temperature columns for a gas or electron medium follow the velocity and magnetic field
#    columns, and they are required if the material mix uses these quantities. In SKIRT 9, they precede the velocity
#    and magnetic field columns, and the material mix has a default value for a missing column.
#  - A dust medium or an imported geometry no longer imports a metallicity and a temperature. In SKIRT 9, the imported
#    mass or density is multiplied by the metallicity, and set to zero for the entities with a temperature above a
#    given maximum temperature. In SKIRT 10, the import file must provide the resulting mass or density. A file without
#    metallicity and temperature columns, or for which these columns were not imported, needs no conversion.
#
# The function expects the following arguments:
#  - \em inpath: the file path of the existing import file, interpreted as described for the pts.utils.absPath()
#    function; a column text file in an HDF5 file is not supported.
#  - \em outpath: the file path of the converted import file; the file must not yet exist.
#  - \em inColumns: a sequence of strings with the names of the first columns in the existing file, in order.
#  - \em outColumns: a sequence of strings specifying the first columns in the converted file, in order.
#  - \em maxTemperature: the maximum temperature in K, or zero if there is no temperature cutoff.
#
# A column is named as in SKIRT, for example "position x", "size h", "box xmin", "mass density", "velocity x", or
# "temperature". The names x, y, z, h, vx, vy, vz, Bx, By, Bz, Z, and T can be used as a shorthand. The names are case
# sensitive, because they distinguish the cylindrical radius R from the spherical radius r. A column in the converted
# file is specified in one of the following ways:
#  - name: copy the column with this name from the existing file.
#  - name*name: multiply the values in the first column by those in the second, dimensionless column. For example,
#    "mass*Z" is the mass multiplied by the metallicity.
#  - name=value: add a column with a constant value, expressed in the default unit listed for the column in the SKIRT
#    documentation. For example, "T=1e4" is a constant temperature of 10000 K.
#
# A column in \em inColumns that does not occur in \em outColumns is removed. Any columns in the existing file beyond
# those listed in \em inColumns, such as other parameters for the material mix, are copied behind the other columns.
#
# If there is a maximum temperature, the values in all mass, density, and number columns are set to zero for the
# entities with a higher temperature. SKIRT ignores smoothed particles with zero mass, so that the result is the same as
# removing these particles. The function compares the temperature with the maximum temperature in K, as SKIRT 9 does.
#
# The function replaces the column information lines in the header by lines with the names used by SKIRT, so that SKIRT
# 10 can match the columns by name. The units are those in the existing file, or the default units if the file has no
# column information. In the latter case, the names and units of any additional columns are unknown. The function then
# omits the column information altogether, and logs a warning, because SKIRT requires information for all columns or
# for none.
#
# A value that is not changed retains its original text, and a changed value is written with the shortest representation
# that reproduces the double-precision result. All other lines are copied unchanged, including comment lines and the
# lines of an adaptive mesh file that start with an exclamation mark. A comment line describing the conversion is added
# to the header. The function handles the file line by line, so that the size of the file is not limited by memory.
#
def convertImportFile(inpath, outpath, inColumns, outColumns, *, maxTemperature=0.):
    # function to get the full name of a column
    def fullName(name):
        name = " ".join(name.split())
        name = _importColumnAliases.get(name, name)
        if name not in _importColumns:
            raise ut.UserError("Unknown import column '{}'; use one of these names (case sensitive): {}".format(name,
                               ", ".join(list(_importColumnAliases) + list(_importColumns))))
        return name

    # function to get the zero-based index in the existing file for a column with a given name
    def inIndex(name):
        name = fullName(name)
        if name not in inNames: raise ut.UserError("The existing import file has no column '{}'".format(name))
        return inNames.index(name)

    # verify the arguments
    inpath = ut.absPath(inpath)
    outpath = ut.absPath(outpath)
    if not inpath.is_file():
        raise ut.UserError("Import file does not exist: {}".format(inpath))
    if outpath.exists():
        raise ut.UserError("Converted file already exists: {}".format(outpath))
    inNames = [ fullName(name) for name in inColumns ]
    if len(inNames) == 0 or len(outColumns) == 0:
        raise ut.UserError("The lists of columns cannot be empty")

    # for each output column, get the name, the index of the input column (or None), the index of the multiplier column
    # (or None), and the text of the constant value (or None)
    outNames = []
    recipes = []
    for spec in outColumns:
        if "=" in spec:
            name, value = spec.split("=", 1)
            try:
                float(value)
            except ValueError:
                raise ut.UserError("Constant value for column is not a number: {}".format(spec))
            outNames.append(fullName(name))
            recipes.append((None, None, value.strip()))
        elif "*" in spec:
            name, multiplier = spec.split("*", 1)
            if _importColumns[fullName(multiplier)] != "1":
                raise ut.UserError("Multiplier column is not dimensionless: {}".format(spec))
            outNames.append(fullName(name))
            recipes.append((inIndex(name), inIndex(multiplier), None))
        else:
            outNames.append(fullName(spec))
            recipes.append((inIndex(spec), None, None))
    for names in (inNames, outNames):
        if len(set(names)) != len(names): raise ut.UserError("Duplicate column in list: {}".format(", ".join(names)))

    # prepare for the temperature cutoff
    if maxTemperature < 0:
        raise ut.UserError("The maximum temperature must be positive or zero")
    cutoff = maxTemperature > 0
    massIndices = [ index for index, name in enumerate(outNames) if name in _importMassColumns ]
    if cutoff:
        temperatureIndex = inIndex("temperature")
        if not massIndices: raise ut.UserError("A maximum temperature requires a mass or density column")

    # determine whether the data lines can be copied unchanged
    numColumns = len(inNames)
    unchanged = not cutoff and recipes == [ (index, None, None) for index in range(numColumns) ]

    # function to convert a data line; returns the converted line and a flag indicating a temperature above the maximum
    def convertedLine(line, lineNumber):
        values = line.split()
        if len(values) < numColumns:
            raise ut.UserError("Line {} has {} columns rather than at least {}".format(lineNumber, len(values),
                                                                                        numColumns))
        if unchanged: return line, False
        try:
            result = [ constant if index is None else values[index] if multiplier is None
                       else repr(float(values[index]) * float(values[multiplier]))
                       for index, multiplier, constant in recipes ]
            hot = cutoff and float(values[temperatureIndex]) > maxTemperature
        except ValueError:
            raise ut.UserError("Line {} has a value that is not a number".format(lineNumber))
        if hot:
            for index in massIndices: result[index] = "0"
        return " ".join(result + values[numColumns:]) + line[len(line.rstrip()):], hot

    # convert the file; the text encoding of any comments does not matter
    numHot = 0
    encoding = dict(encoding="utf8", errors="surrogateescape", newline="")
    with open(inpath, **encoding) as infile:
        try:
            with open(outpath, "x", **encoding) as outfile:
                # read all lines up to and including the first data line
                lines = []
                for line in infile:
                    lines.append(line)
                    if line.strip() and not line.lstrip().startswith(("#", "!")): break
                else:
                    raise ut.UserError("Import file has no data: {}".format(inpath))
                lineNumber = len(lines)
                firstLine = lines.pop()

                # write these lines, replacing the column information in the header
                description = "# Converted from SKIRT 9 by PTS: columns ({}) to ({}){}".format(
                                ", ".join(inColumns), ", ".join(outColumns),
                                ", with zero mass or density above {:g} K".format(maxTemperature) if cutoff else "")
                outfile.writelines(_convertedImportHeader(lines, firstLine, inNames, outNames, recipes, description))

                # write the data lines
                line, hot = convertedLine(firstLine, lineNumber)
                outfile.write(line)
                numHot += hot
                for line in infile:
                    lineNumber += 1
                    if line.strip() and not line.lstrip().startswith(("#", "!")):
                        line, hot = convertedLine(line, lineNumber)
                        numHot += hot
                    outfile.write(line)
        except FileExistsError:
            raise ut.UserError("Converted file already exists: {}".format(outpath))
        except:
            outpath.unlink(missing_ok=True)
            raise
    logging.info("Converted {} into {}".format(inpath, outpath))
    if cutoff:
        logging.info("Set the mass or density to zero for {} entities above {:g} K".format(numHot, maxTemperature))

## This helper function for convertImportFile() converts the lines preceding the first data line of an import file.
# It returns a list with the converted lines, including the specified description of the conversion.
def _convertedImportHeader(lines, firstDataLine, inNames, outNames, recipes, description):
    ending = "\r\n" if firstDataLine.endswith("\r\n") else "\n"

    # separate the column information lines, in the syntax recognized by SKIRT, from the other lines; the header ends at
    # the first line that starts with an exclamation mark, if any
    endIndex = next((index for index, line in enumerate(lines) if line.lstrip().startswith("!")), len(lines))
    lines, remainder = lines[:endIndex], lines[endIndex:]
    syntax = re.compile(r"#\s*column\s*\d*\s*:\s*([^()]*)\(\s*([a-zA-Z0-9/]*)\s*\)\s*", re.IGNORECASE)
    header = []
    others = []
    insertIndex = None
    for line in lines:
        match = syntax.fullmatch(line.strip())
        if match:
            if insertIndex is None: insertIndex = len(others)
            header.append((" ".join(match.group(1).split()), match.group(2)))
        else:
            others.append(line)

    # without column information, use the default units, and add the new information at the end of the header
    if not header:
        insertIndex = len(others)
        values = firstDataLine.split("#")[0].split()
        if len(values) > len(inNames):
            logging.warning("Import file has no column information and {} additional columns with an unknown name and "
                            "unit; converted file has no column information".format(len(values) - len(inNames)))
            return others + [description + ending] + remainder
        header = [ (name, _importColumns[name]) for name in inNames ]
    if len(header) < len(inNames):
        raise ut.UserError("Import file has information for {} columns rather than at least {}".format(len(header),
                                                                                                       len(inNames)))
    units = [ unit for _, unit in header[:len(inNames)] ]

    # the values of these columns are interpreted by this function
    for name, unit in zip(inNames, units):
        if (name == "temperature" and unit not in ("", "K")) or (name == "metallicity" and unit not in ("", "1")):
            raise ut.UserError("Column '{}' has unit '{}' rather than '{}'".format(name, unit, _importColumns[name]))

    # construct the new information, avoiding an additional column with a name that refers to one of the other columns
    def normalized(name):
        name = _importColumnAliases.get(name, name)
        return " ".join(name.replace("_", " ").replace("-", " ").lower().split())
    outHeader = [ (name, _importColumns[name] if recipe[0] is None else units[recipe[0]])
                  for name, recipe in zip(outNames, recipes) ]
    reserved = { normalized(name) for name in outNames }
    outHeader += [ ("additional " + name if normalized(name) in reserved else name, unit)
                   for name, unit in header[len(inNames):] ]
    info = [ "# column {}: {} ({}){}".format(index, name, unit, ending)
             for index, (name, unit) in enumerate(outHeader, start=1) ]
    return others[:insertIndex] + info + [description + ending] + others[insertIndex:] + remainder

# -----------------------------------------------------------------
