# PACO (PAthway COmparator)
Shiny R web-app for comparing perturbed pathways associated to different phenotypes.

<b>URL:</b>
<a href="https://paco.dioncogen.eu/">https://paco.dioncogen.eu/</a>.

<h2>Input data</h2>

Three types of text files can be uploaded by the user for pathway comparison:
- Custom file
- MITHrIL perturbation file
- PHENSIM simulation file

Example files are available in the "Data" folder.

Currently supported organisms:
- Human
- Mouse
- Rat
- Worm
- Fly
- Zebrafish
- Arabidopsis

More organisms will be supported in the future.

<h3>Custom file</h3>

The user can provide the app with any custom text file containing a score for each biological element.
The first line of the text file must contain the common name of one of the supported organisms (e.g. 'Human', 'Mouse') to which biological elements belong. 
The following lines indicate for each biological entity (gene, miRNAs, compound) a perturbation score.
Nodes are referred to by the id of the corresponding biological element, which must be: 
- The Entrez ID for genes
- The miRBase entry name for miRNAs
- The ChEBI id, the KEGG COMPOUND id or the KEGG GLYCAN id for chemical compounds
- The KEGG DRUG id for drugs
Perturbation score can be any real number (positive, negative or zero).

Example:

<pre>
Human
6197	-3.74
6196	0
hsa-miR-199b-3p	0
hsa-miR-128-3p	2.5
hsa-miR-214-3p	0
chebi:43474	0
</pre>

<h3>MITHrIL perturbation file</h3>

MITHrIL evaluate the de-regulation of pathways due to expression changes of one or more pathway elements. MITHrIL requires a list of biological entities with their log-fold expression changes as input. De-regulation of pathway nodes is measured by a perturbation score, which can be positive or negative. MITHril is available as a command line tool (<a href="https://github.com/alaimos/mithril-standalone">https://github.com/alaimos/mithril-standalone</a>), and its output is a perturbation file that can be directly uploaded as input to PACO. The scores associated with nodes and used by PACO are the values of the "Perturbation" column.

Example:

<pre>
# Pathway Id	Pathway Name	Gene Id	Gene Name	Perturbation	Accumulator	pValue
path:hsa00190	Oxidative phosphorylation - Enriched	64077	LHPP	0.45	1.36	1.0
path:hsa00190	Oxidative phosphorylation - Enriched	5464	PPA1	2.10	3.56	1.0
path:hsa00190	Oxidative phosphorylation - Enriched	hsa-miR-101-3p	hsa-miR-101-3p	-0.79	-2.45	1.0
</pre>

<h3>PHENSIM simulation file</h3>

PHENSIM (PHENotype SIMulator) (<a href="https://phensim.tech/">https://phensim.tech/</a>) is a tool developed to simulate the de-regulation of pathways biological elements, as a result of the over- or under-expression of user-specified molecules (e.g. genes or miRNAs). De-regulation of pathway nodes is measured by an activity score, which can be positive or negative, denoting a biological element which is more or less active than normal condition. Scores associated to nodes are the values of "Activity Score" column.

Example:

<pre>
# Pathway Id	Pathway Name	Node Id	Node Name	Is Endpoint	Is Direct Target	Activity Score	P-Value	Adjusted P-Value	Log-Probabilities (Activation, Inhibition, Others)	Pathway Activity Score	Pathway p-value	Pathway Adjusted p-value	Pathway Log-Probabilities (Activation, Inhibition, Others)	Direct Targets	Average Node Perturbation	Average Pathway Perturbation
R-HSA-198753	ERK/MAPK targets	6197	RPS6KA3	Yes	No	0.0	0.9980000000000008	1.0	-20.72326583994641,-20.72326583994641,-1.999999945436137E-9	0.0	0.5760000000000004	1.0	-20.72326583994641,-20.72326583994641,-1.999999945436137E-9		0.0	-2.4006391023997053E-5
R-HSA-198753	ERK/MAPK targets	6196	RPS6KA2	No	No	0.0	0.9960000000000008	1.0	-20.72326583994641,-20.72326583994641,-1.999999945436137E-9	0.0	0.5760000000000004	1.0	-20.72326583994641,-20.72326583994641,-1.999999945436137E-9		0.0	-2.4006391023997053E-5
R-HSA-198753	ERK/MAPK targets	hsa-miR-199b-3p	hsa-miR-199b-3p	No	No	0.0	0.9970000000000008	1.0	-20.72326583994641,-20.72326583994641,-1.999999945436137E-9	0.0	0.5760000000000004	1.0	-20.72326583994641,-20.72326583994641,-1.999999945436137E-9		-6.314636151692764E-13	-2.4006391023997053E-5
</pre>

<h2>Examples of usage</h2>

We want to compare perturbed immune system pathways (specifically the "Interferon Signaling" pathway) in mice and humans, following the upregulation of Interferon (IFN)-stimulated gene 15 (ISG15), a ubiquitin-like protein that functions both as an extracellular cytokine and an intracellular protein modifier.

<h3>1. Collect data</h3>

As a preliminary step, we first run two simulations using PHENSIM by upregulating ISG15 in humans and mice, respectively.

Connect to the <a href="https://phensim.tech/">PHENSIM web portal</a>[^1]. Click on "Simulations" on the left sidebar. From the simulation page that appears, clik on "New simple simulation". 

![PHENSIM_Portal](https://github.com/user-attachments/assets/0eca77c6-0251-44cd-bee1-700c17196415)

Following the guided procedure, indicate a name for the new simulation and select "Homo sapiens" as organism. Next, write "ISG15" in the filter of "NAME" column and click on the red up-arrow to include ISG15 as up-regulated gene in the simulation. Finally, select the option "Add REACTOME pathways" in the "SELECT OPTIONAL PARAMETERS" tab to include REACTOME pathways in the simulation and click on "Create simulation" to run PHENSIM.

![PHENSIM_Simulation](https://github.com/user-attachments/assets/7a7bc7ee-3cf2-4209-b0b0-42f87fcd5041)

The launched simulation will then appear on the list of all simulations launched so far by the user using the PHENSIM portal, accessible by clicking on "Simulations" on the left sidebar. When the simulation ends, i.e. the value of the "STATUS" column in the table is "Completed", download the PHENSIM simulation file as follows:
- Go to the "Simulations" panel
- Click on "Show simulation" ('eye' icon on the right)
- Go to the "Download results" box at the bottom of the page and click "Download raw results."

![PHENSIM_Results](https://github.com/user-attachments/assets/f52c9d9b-45ce-40bf-99bc-394b99759c53)

To perform a PHENSIM simulation by upregulating ISG15 in mice, repeat the same steps on the PHENSIM portal, selecting now "Mus Musculus" as organism.


<h3>2. Upload data into PACO</h3>

Next, upload the two files into PACO and click on the "Compare" button. 

![PACO_Upload](https://github.com/user-attachments/assets/9a1ad865-2e21-433d-948e-904986d64cde)


<h3>3. Comparison of pathway nodes</h3>

Once the upload is completed, in the "Node Comparison" panel on the right, a table is shown with the activity score of all orthologous human and mouse genes in their relative meta-pathway. 

The table is visualized as a heatmap with red cells denoting nodes that are more active than normal condition and blue cells indicating nodes that are less active than normal condition, according to the PHENSIM simulations. Results are sorted (in descending order) by the delta between the activity scores of the human and the corresponding mouse ortholog gene, so that the genes with the highest difference in activity score between the two simulations are shown first. A dropdown menu on the top lets the user filter results for genes belonging to one or more selected pathways.

Let's select "Interferon Signaling" from the drop-down menu and see which nodes have the highest differences between the two species. One of them is gene IRF3.

![PACO_Node_Comparison](https://github.com/user-attachments/assets/9243fa0d-46e2-492e-9638-1b46e5018927)


<h3>4. Comparison of pathway networks</h3>

Now, we want to investigate the role of IRF3 in the network of "Interferon Signaling" pathway, highlighting which are the closest nodes in the network and how they regulate IRF3 gene in human and mouse. To this aim, select the "Network View" panel on the top.

![PACO_Network_View](https://github.com/user-attachments/assets/60d46b2e-0cb8-4adb-8253-dd63ab286dec)

The "Network View" panel is used for pathway visualization, according to a set of visualization filters established through a 3-step workflow. The first step is the selection of the type of search (by pathway or by node) and the type of visualization (ego-network of a node or all paths passing through a node).

<h4>4.1 Search by pathway</h3>

In the search by pathway, the user first chooses one or more pathways to investigate and then one or more genes that belong to the previously selected pathways.

Let's make two examples of search by pathway. 

In the first example, we want to visualize the ego-network of IRF3 gene in the "Interferon Signaling" pathway. In "Search by" select "Pathway" and as "Output type" select "Ego-network". "Max hops" is the maximum distance of nodes to visualize in the ego-network of IRF3: let's keep 1 to visualize only the immediate predecessors and successors of IRF3 in the two species and their links. Then, click on "Next".

![PACO_Network_View](https://github.com/user-attachments/assets/60d46b2e-0cb8-4adb-8253-dd63ab286dec)

In the next step, select "Interferon Signaling" in the "Pathway" drop-down menu and click again on "Next".

![PACO_bypathway_path](https://github.com/user-attachments/assets/db91832c-31d9-467b-8a86-db69488a7ae0)

Then, choose "IRF3" (the human gene) or "Irf3" (the ortholog of IRF3 in mouse) in the "Node" drop-down menu.

![PACO_bypathway_node](https://github.com/user-attachments/assets/5a336440-89c7-4a0b-9f6f-8337078de324)

Finally, the requested ego-networks of IRF3 gene in human and mouse will be visualized as a multilayer network, where layers correspond to the species we are comparing. Dashed lines connect orthologous genes and miRNAs or equal drugs and compounds which are present in the compared layers. Nodes are colored according to their PHENSIM activity score (red for positive scores, blue for negative scores, gray for non-active nodes). Node borders are colored according to the layer they belong to. Square nodes (if present) represent pathway endpoints (nodes whose function is reported to significantly affect the pathway activity).

Layers to be included in the visualization (up to 3) can be chosen through the "Layer" drop-down menu. By default, only genes and miRNAs are shown in the network, but compounds and drugs (if present) can be included in the visualization by selecting "Show compounds" and "Show drugs".

![PACO_bypathway_network](https://github.com/user-attachments/assets/8789b777-ef48-46ef-868b-e1533b803b23)

If one or more pathways and nodes are selected for the search, the multilayer network will show the union of the ego-networks of all selected genes in the union of all selected pathways.

As a second example, we want to visualize all paths of maximum length 2 which start from IRF3 (forward paths) or ends into IRF3 (backward paths) in the Interferon Signaling pathway and pass only through active nodes. The goal is to better understand how upstream and downstream genes of IRF3 in the pathway affect the activity of IRF3, i.e. investigate causes and effects of the different activity pattern of IRF3 in human and mouse.

First, click on "Mode" (on top of the "Network View" panel) or "Start over" (above the "Layer" drop-down menu) to restart the search.

Select "Search by" --> "Pathway" and "Output type" --> "All paths". Keep "Backward paths", "Forward paths" and "Show only perturbed nodes" as selected, in order to visualize both backward and forward paths passing only through active nodes. Set "Max hops" to 2 in order to find paths of maximum length equal to 2. Then, click on "Next" to proceed with the search.

![PACO_bypathway_allpaths](https://github.com/user-attachments/assets/4ef96dc6-9552-4e6f-9f2b-7ebe763bde26)

In the next 2 steps, select again "Interferon Signaling" as "Pathway" and "IRF3" as "Node".

A new multilayer network will be visualized showing all requested backward and forward paths of IRF3 in human and mouse passing through perturbed nodes.

![PACO_bypathway_allpaths_net](https://github.com/user-attachments/assets/0df54a6d-f005-4c22-949b-5d8e86b5241a)

The network visualization help clarify why there is a different activation pattern of IRF3 gene in human and mouse, showing some active genes that are present in the Interferon Signaling of mouse but missing in the human counterpart.

<h4>Search by node</h4>

The search by node works similarly to the search by pathway, with the only difference that the search starts by first selecting one or more nodes and then choosing one or more pathways in which the previously selected nodes are present.


<h2>References:</h2>

- Micale G, Alaimo S, Pulvirenti A (2025). <i>PACO: a Shiny app for comparing perturbed pathways associated with different phenotypes.</i> Bioinformatics Advances 5(1). <a href="https://doi.org/10.1093/bioadv/vbaf212">https://doi.org/10.1093/bioadv/vbaf212</a>

- Alaimo S, Rapicavoli RV, Marceca GP, La Ferlita A, Serebrennikova OB, et al. (2021). <i>PHENSIM: Phenotype Simulator.</i> PLOS Computational Biology 17(6): e1009069. <a href="https://doi.org/10.1371/journal.pcbi.1009069">https://doi.org/10.1371/journal.pcbi.1009069</a>

- Alaimo S, Giugno R, Acunzo M, Veneziano D, Ferro A, Pulvirenti A (2016). <i>Post-transcriptional knowledge in pathway analysis increases the accuracy of phenotypes classification.</i> Oncotarget 7(34):54572-54582. <a href="https://doi.org/10.18632/oncotarget.9788">https://doi.org/10.18632/oncotarget.9788</a>


[^1]: Before using PHENSIM web portal, a registration is required. After registration, log in to start new simulations.
