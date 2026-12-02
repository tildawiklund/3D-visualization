# ------ THE FOLLOWING PART USES THE RULES FROM ROSETTA AND CONNECTS TO CYTOSCAPE TO CREATE 3D VIEW --------
# For it to work, Cy3D must be downloaded
library(RCy3)
library(devtools)

library(data.table)
rules <- readRDS("RhCMVSIV_Pulinkalaetal.rds") # needs to be in same folder
fwrite(rules,'rules_in_excel.csv', sep = ";")



# The code for connecting to github (and that supports the 3D visualisation)
#devtools::install_github("tildawiklund/Cytoscape-3D-visualisation")

# or, to load it without installing (good when editing)
devtools::load_all("/Users/tildawiklund/Desktop/Slutkursen/Cytoscape-3D-visualisation")

library(csVisuNet)

# Open cytoscape app
cytoscapePing() # to see if Cytoscape is open


# ---- For 3D visualisation ---- 
# Switch to Cy3D 3D view - THIS IS MANDATORY FOR 3D FUNCTION
commandsRun("cy3d set renderer rendererID=org.baderlab.cy3d") 

# Generate info for 3D Cytoscape + connect
vis <- visunetcyto3D(rules, 
                     minAcc = 0.8, 
                     minSupp = 6, 
                     minDecisionCoverage = 0.1,
                     format = "force-directed",
                     title = "Force-directed, nodeConnection, RhCMVSIV",
                     Z="NodeConnection") 
vis <- visunetcyto3D(rules, 
                     minAcc = 0.8, 
                     minSupp = 6, 
                     minDecisionCoverage = 0.1,
                     format = "force-directed",
                     title = "Force-directed, meanDecisionCoverage, RhCMVSIV",
                     Z="meanDecisionCoverage")
vis <- visunetcyto3D(rules, 
                     minAcc = 0.8, 
                     minSupp = 6, 
                     minDecisionCoverage = 0.1,
                     format = "force-directed",
                     title = "Force-directed, meanAcc, RhCMVSIV",
                     Z="meanAcc")
vis <- visunetcyto3D(rules, 
                     minAcc = 0.8, 
                     minSupp = 6, 
                     minDecisionCoverage = 0.1,
                     format = "force-directed",
                     title = "Force-directed, meanSupp, RhCMVSIV",
                     Z="meanSupp")
vis <- visunetcyto3D(rules, 
                     minAcc = 0.8, 
                     minSupp = 6, 
                     minDecisionCoverage = 0.1, 
                     format = "circular",
                     title = "Circular, NodeConnection, RhCMVSIV",
                     axes=FALSE) 

# This one is to show what happens when entering a wrong Z and format
vis <- visunetcyto3D(rules, 
                     minAcc = 0.8, 
                     minSupp = 6, 
                     minDecisionCoverage = 0.1, 
                     title = "Testing",
                     format ="test",
                     Z= "t") 


#  ---- 


# ---- For 2D visualisation ---- 
# Switch to Cy3D 3D view - THIS IS MANDATORY FOR 3D FUNCTION
commandsRun("cy3d set renderer rendererID=org.cytoscape.ding") # 2D

# For Go annotations - install with BiocManager::install("org.Mmu.eg.db")
library(clusterProfiler)
library(org.Hs.eg.db)
# Generate info for 2D Cytoscape + connect
vis <- visunetcyto(rules, 
                   minAcc = 0.8, 
                   minSupp = 6, 
                   minDecisionCoverage = 0.1, 
                   title = "2D visualisation RhCMVSIV")


# ---- 


# -------------------------------------------------------------------

# This part is optional to check on the node info used in Cytoscape
library(data.table)
fwrite(vis$all$nodes,'vis_nodes.csv', sep = ";")
fwrite(vis$all$edges,'vis_edges.csv', sep = ";")



# To see what version of Cytoscape you are on
cytoscapeVersionInfo ()

