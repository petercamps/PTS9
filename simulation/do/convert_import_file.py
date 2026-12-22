#!/usr/bin/env python
# -*- coding: utf8 -*-
# *****************************************************************
# **       PTS -- Python Toolkit for working with SKIRT          **
# **       © Astronomical Observatory, Ghent University          **
# *****************************************************************

## \package pts.simulation.do.convert_import_file Convert a SKIRT 9 import file to SKIRT 10
#
# This script converts an import file for a medium or geometry from SKIRT 9 to SKIRT 10 by rearranging its columns:
#  - For a gas or electron medium, SKIRT 10 expects the metallicity and temperature columns behind the velocity and
#    magnetic field columns, and it requires these columns if the material mix uses them.
#  - For a dust medium or an imported geometry, SKIRT 10 no longer offers the \em importMetallicity and
#    \em importTemperature options, so that the import file must provide the effective mass or density. If these options
#    were both turned off, the import file does not need to be converted.
#
# When upgrading a ski file, PTS logs the appropriate command for each import file that needs to be converted. See the
# pts.simulation.text.convertImportFile() function for more information.
#
# The script takes the following arguments:
#  - \em inFilePath (positional string argument): the file path of the SKIRT 9 import file; a column text file
#    in an HDF5 file is not supported.
#  - \em outFilePath (positional string argument): the file path of the converted import file, which must not yet
#    exist.
#  - \em inColumns (positional string argument): a comma-separated list with the names of the columns in the SKIRT 9
#    import file, in order. Additional columns, such as other parameters for the material mix, do not need to be listed.
#    They are copied to the end of each line.
#  - \em outColumns (positional string argument): a comma-separated list specifying the columns in the converted file,
#    in order. Each item is the name of a column to be copied, a product such as "mass*Z", or a constant value such as
#    "T=1e4".
#  - \em maxTemperature (float): the value of the \em maxTemperature option in K, or zero if there is no
#    temperature cutoff (the default). The mass or density is set to zero for entities with a higher temperature.
#
# The columns are named as in SKIRT, for example "position x", "size h", "box xmin", "mass density", or "temperature".
# The names x, y, z, h, vx, vy, vz, Bx, By, Bz, Z, and T can be used as a shorthand. The names are case sensitive.
#
# For example, the following command moves the temperature behind the velocity in a file with gas particles:
#
#     pts convert_import_file galaxy.txt galaxy_gas.txt "x,y,z,h,mass,T,vx,vy,vz" "x,y,z,h,mass,vx,vy,vz,T"
#
# The following command converts a file with gas particles for use with a dust medium, multiplying the mass by the
# metallicity and excluding the particles with a temperature above 8000 K:
#
#     pts convert_import_file galaxy.txt galaxy_dust.txt "x,y,z,h,mass,Z,T" "x,y,z,h,mass*Z" --maxTemperature 8000
#

# -----------------------------------------------------------------

def do( inFilePath : (str,"file path of the SKIRT 9 import file"),
        outFilePath : (str,"file path of the converted import file"),
        inColumns : (str,"comma-separated names of the columns in the SKIRT 9 import file"),
        outColumns : (str,"comma-separated columns in the converted import file, e.g. T, mass*Z, or T=1e4"),
        maxTemperature : (float,"maximum temperature in K, or zero if there is no temperature cutoff") = 0.,
        ) -> "convert a SKIRT 9 import file for a medium or geometry to SKIRT 10":

    import pts.simulation as sm

    sm.convertImportFile(inFilePath, outFilePath, inColumns.split(","), outColumns.split(","),
                         maxTemperature=maxTemperature)

# -----------------------------------------------------------------
