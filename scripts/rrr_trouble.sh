## refdb
# install packages for curl, openssl, systemfonts, xml2, terra
sudo apt install -y pkg-config libcurl4-openssl-dev libssl-dev libfontconfig1-dev libxml2-dev gdal-bin libgdal-dev 

#straight up install from github
remotes::install_github("ropensci/bold")
remotes::install_github("fkeck/refdb")

#still problems
# sudo apt-get install --reinstall libcurl4-openssl-dev libssl-dev libfontconfig1-dev libxml2-dev 

# SHOULD FIX PROBLEMS WITH THE FOLLOWING PACKAGES    
# XML
# httr (curl, openssl)
# crul (curl)
# ggforce (systemfonts)
# raster (terra)
# wikipediR (httr)
# solrium (crul, xml2)
# rredlist (crul)R 
# worrms (crul)
# natserv (crul)
# rentrez (XML, httr)
# bold (xml2, crul)
# ggraph (ggforce)
# eaflet (raster)
# WikidataQueryServiceR (httr, wikipediR)
# rotl (curl, httr, rentrez)
# ritis (solrium, crul)
# WikidataR (httr, wikipediR, WikidataQueryServiceR)
# wikitaxa (WikidataR, curl, crul, xml2)
# raxize (crul, xml2, bold, rredlist, rotl, ritis, worrms, natserv, wikitaxa)

## tidyverse
# install packages for textshaping
sudo apt install -y libharfbuzz-dev libfribidi-dev

# SHOULD FIX PROBLEMS WITH THE FOLLOWING PACKAGES
# ragg (textshaping)