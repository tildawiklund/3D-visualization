# ------ THE FOLLOWING PART USES THE RULES FROM ROSETTA AND CONNECTS TO CYTOSCAPE TO CREATE 3D VIEW --------
# For it to work, Cy3D must be downloaded
library(RCy3)
library(devtools)

library(data.table)
rules <- readRDS("RhCMVSIV_Pulinkalaetal.rds") # needs to be in same folder
fwrite(rules,'rules_in_excel.csv', sep = ";")

# to see content
colnames(rules)
head(rules)

# if rules is a data.frame from RuleExperiment / R.ROSETTA
nrow(rules)
sum(rules$accuracy >= 0.8 & rules$support >= 6 & rules$decisionCoverage >= 0.1)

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
vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "Circular + Node conn, RhCMVSIV", Z = "Node connection", layout = "circular") 
vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "Force directed + Node conn, RhCMVSIV", Z = "Node connection", layout = "force-directed") 




vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "Force directed, 3D, RhCMVSIV, Z = Node connection", Z = "Node connection") 

vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "3D, RhCMVSIV, Z = Node connection") 
vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "TEST with parameter = mean Supp", Z="meanSupp") 
vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "TEST with parameter = meancoverage", Z = "meanDecisionCoverage") 
vis <- visunetcyto3D(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "TEST with parameter = meanAcc", Z = "meanAcc") 


#  ---- 


# ---- For 2D visualisation ---- 
# Switch to Cy3D 3D view - THIS IS MANDATORY FOR 3D FUNCTION
commandsRun("cy3d set renderer rendererID=org.cytoscape.ding") # 2D

# For Go annotations - install with BiocManager::install("org.Mmu.eg.db")
library(clusterProfiler)
library(org.Hs.eg.db)
# Generate info for 2D Cytoscape + connect
vis <- visunetcyto(rules, minAcc = 0.8, minSupp = 6, minDecisionCoverage = 0.1, title = "2D visualisation RhCMVSIV")


# ---- 


# -------------------------------------------------------------------

# This part is optional to check on the node info used in Cytoscape
library(data.table)
fwrite(vis$all$nodes,'vis_nodes.csv', sep = ";")
fwrite(vis$all$edges,'vis_edges.csv', sep = ";")



# To see what version of Cytoscape you are on
cytoscapeVersionInfo ()

