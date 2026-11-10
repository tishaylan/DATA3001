#!/usr/bin/env python
"""
Python script to download selected files from gdex.ucar.edu.
After you save the file, don't forget to make it executable
i.e. - "chmod 755 <name_of_script>"
"""
import sys, os
from urllib.request import build_opener

opener = build_opener()

filelist = [
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2003.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2004.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2005.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2006.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2007.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2008.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2009.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2010.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2011.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2012.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2013.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2014.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2015.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2016.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2017.nc',
  'https://request.gdex.ucar.edu/dsrqst/KAUTA967146/967146.tmpsf.ts_oaflux_2018.nc'
]

for file in filelist:
    ofile = os.path.basename(file)
    sys.stdout.write("downloading " + ofile + " ... ")
    sys.stdout.flush()
    infile = opener.open(file)
    outfile = open(ofile, "wb")
    outfile.write(infile.read())
    outfile.close()
    sys.stdout.write("done\n")