# Introduction
In this document I explain how I performed the stream network analysis, meaning: 
1. what kind of initial issues exist and how to preprocess the network to fix them
2. How to calculate the Shreve stream magnitude
3. How to delineate the streams from a DEM and calculate Watersheds for every node in the network
I further give some food for thought on the accuracy of the calculated variables and how one could choose ranges to select "sampling units".
# Method
## Setup working environment
We first load the necessary packages, set the working directory, load the Shreve.R function, set the map mode to "view" so we can later inspect the network components more dynamically and load the Lithuanian stream network into our environment.

```
library(tidyverse)
library(units)
library(sf)
library(sfnetworks)
library(tidygraph)
library(whitebox)
library(tmap)
library(doParallel)
library(parallelMap)

setwd("C:/Users/Daniel Enns/Documents/Promotion/Nathan stuff")

source("C:/Users/Daniel Enns/Documents/Promotion/MZB/Enns-et-al.-3/R/Shreve.R")

tmap_mode("view")

# load network
streams <- st_read("./UETK_2024-05-02.gdb", layer = "upes_l")
```
## Initial network construction and issue analysis
If we would construct an initial `sf_network` from the `streams` object and use it to calculate stream magnitude for each node (or even by simply checking the `from` and `to` columns in the edges list), it becomes apparent that several issues exist, which needs to be fixed to make the network usable for routing. 
```
# convert to  sf_network
str_net <- streams %>% st_cast("LINESTRING") %>% as_sfnetwork(., precision = 10) %>% convert(to_spatial_smooth)

# extract edges and nodes
edges <- st_as_sf(str_net, "edges")
nodes <- st_as_sf(str_net, "nodes") %>% mutate("ID" = rownames(.))
```
We can filter for edges where the `to` entry does not appear in the `from` column, wich gives us edges of the estuaries and unconnected edges.
```
# identify unconnected edges and nodes
unc_edges <- edges %>% filter(!(to %in% from))
unc_nodes <- nodes %>% filter(ID  %in% unc_edges$to)

# visualize
tm_shape(edges) + tm_lines(lwd = 2, id = "to", col = "cyan") +
  tm_shape(unc_edges) + tm_lines(lwd = 2, id = "to", col = "orange") +
  tm_shape(unc_nodes) + tm_dots(col = "black", id = "ID")
```
There are two reasons why some edges ar not fully connected:
1. the `as_sfnetwork()` function can only connect the ends of individual linestrings with each other. Thus, if there is a large linestring (e.g. a large river) other linstrings, ending in the middle section of the larger one, cannot be connected.
2. Some linestrings have a false reverse flow in upstream direction.
The first issue can be adressed in the following way: We create a network from the subset of only fully connected edges and blend in the end-nodes of the unconnected edges (the `tolerance` parameters may need some adjustment, as 10 meters might not be enough to snap all nodes to the linestrings). Then extract the edges from the subset-network and row-bind them with the unconnected edges. Finally we create a new network, where the smaller streams are now connected to the large rivers. 
To adress the second issue, we again filter for unconnected edges, visually identify the linestrings with reverse flow and note the `to` and `from` column entries, wich will serve as filter criteria. We split all edges by ones which need a change in direction and ones that doesn´t, reverse the former ones, join with the latter and finally create a new fully connected network. 
```
# copy fully connected and left over edges
con_edges <- edges %>% filter(!(from  %in% unc_edges$from))
lo_edges <- edges %>% filter(!(SHAPE %in% c(unc_edges$SHAPE, con_edges$SHAPE)))

# blend in unconnected nodes
net_1 <- bind_rows(con_edges, lo_edges) %>% as_sfnetwork() %>% st_network_blend(unc_nodes, tolerance = set_units(10, "m"))

# get sf of edges
edges_1 <- st_as_sf(net_1, "edges")

# combine with unconnected edges
net_2 <- bind_rows(edges_1, unc_edges) %>% as_sfnetwork(., precision = 10) %>% convert(to_spatial_smooth)

# get edges and nodes of complete network
edges_2 <- st_as_sf(net_2, "edges")
nodes_2 <- st_as_sf(net_2, "nodes") %>% mutate("ID" = rownames(.))

# identify unconnected edges and nodes
unc_edges_2 <- edges_2 %>% filter(!(to %in% from))
unc_nodes_2 <- nodes_2 %>% filter(ID  %in% unc_edges_2$to)

# visualize
tm_shape(edges) + tm_lines(lwd = 2, id = "to", col = "cyan") +
  tm_shape(unc_edges_2) + tm_lines(lwd = 2, id = "to", col = "orange") +
  tm_shape(unc_nodes_2) + tm_dots(col = "black", id = "ID")

# reverse edges NOTE: from and to IDs may vary!
rev_edges <- edges_2 %>% filter(
  from == "756" & to == "757"|
  from == "5761" & to == "5760"|
  from == "2177" & to == "7965"|
  from == "4864" & to == "4863"|
  from == "464" & to == "465"|
  from == "6850" & to == "6851"|
  from == "5004" & to == "5005"|
  from == "6602" & to == "6603"|
  from == "10163" & to == "10162"|
  from == "5708" & to == "5709"|
  from == "9778" & to == "9777"|
  from == "6843" & to == "6842"|
  from == "9322" & to == "9320"|
  from == "10147" & to == "10148"|
  from == "8757" & to == "8755"|
  from == "7646" & to == "7647"|
  from == "7229" & to == "7230"|
  from == "10147" & to == "10148"|
  from == "8441" & to == "8442"|
  from == "6115" & to == "6113"|
  from == "358" & to == "7982"|
  from == "5109" & to == "5110"
)

non_rev_edges <- edges_2 %>% filter(!(SHAPE %in% rev_edges$SHAPE))

# build corrected final network
net_comp <- bind_rows(non_rev_edges, st_reverse(rev_edges)) %>% as_sfnetwork(., precision = 10) %>% convert(to_spatial_smooth)

# get edges and nodes
edges_comp <- st_as_sf(net_comp, "edges")
nodes_comp <-  st_as_sf(net_comp, "nodes") %>% mutate("ID" = rownames(.))
```
## Shreve calculation
We can now calculate the Shreve stream magnitude, which is the sum of sources upstream of a certain node in the network. The values can also be transferred to the edge list. The function to calculate Shreve values is currently on a private repo of mine, but will eventually be made public.
```
# set up cluster
num_cores <- (detectCores()-1)
num_cores %>% makeCluster() %>% registerDoParallel()

# split data into chunks
data_chunks <- nodes_comp %>% split(., ceiling(seq_along(row_number(.)) / (length(row_number(.)) %/% num_cores)))

# run function parallel over data chunks
nodes_comp <- foreach(chunk = data_chunks, .combine = rbind, .packages = c("dplyr", "dtplyr","sf","sfnetworks","tidygraph")) %dopar% {
  chunk %>% rowwise() %>%
    mutate(
      Shreve(net_comp, ID)
    )
}

# add info to edges
edges_comp <- nodes_comp %>% mutate(from = ID) %>% select(from, Shreve) %>%
  st_drop_geometry() %>% left_join(mutate(edges_comp, from = as.character(from)), ., by = "from")

# visualize
tm_shape(edges_comp)+tm_lines(lwd = 2, col = "Shreve")

edges_comp %>% ggplot()+
  geom_histogram(
    aes(x = Shreve),
    fill = "#99CCCC",
    colour = "#000000",
    bins = 10
  )
```
From the histogram and map we can see, that the majority of flowing waterbodies in the lithuanian stream network are small, headwater streams. The Nemunas river is the only waterbody with really high Shreve magnitudes (Shreve = 2982), the next strongest rivers are the Musa (Shreve = 505), Nevezis (Shreve = 516) and the Neris (Shreve = 724). However, the values do not represent real magnitudes for incomplete watersheds!
## Watershed delineation
Work in progress
# Final notes and ideas
Because the lithuanian stream network comprises streams and rivers within the administrative boundaries of the country, the network is incomplete and the Shreve magnitudes (and Watersheds) are inacurate for waterbodies with sources in other countries. Therefore, either a complete network, or informations on these waterbodies are necessary for the development of a new river typology.