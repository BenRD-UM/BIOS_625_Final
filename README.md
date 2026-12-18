Spatial Analysis of Cancer Images
================
Benjamin Daniel and Zack Tripp

# Introduction

## Goal and formulation of the project

Our primary goal for this project was to use big data methods learned
from this course to study cancer imaging data. This stemmed from our
joint interest in performing cancer-related research and in our desire
to tackle a tough problem that uses “real-world” data. While we
initially considered a number of spatially-related datasets and a number
of possible results that our project could produce (e.g. using model
pruning to reduce the size of existing image segmentation models), we
ultimately decided to use a recent paper of Peruzzi (Peruzzi 2026) as a
guideline for how we wish to approach our project.

# Methods and data used

The primary aim of this project was to understand and utilize the
methods of a recent paper (Peruzzi 2026) to study the spatial
distribution of protein markers in cancer-related images. This paper
creates a method called inside-out cross-covariance (IOX) for studying
spatial data, and in the paper itself, this method is applied to
previously studied imaging data on colorectal carcinoma
(<span class="nocase">Christian M. Schürch et al.</span> 2020; C. M.
Schürch et al. 2020). In particular, we decided that the IOX method
would allow us to analyze both the spatial dependence of a fixed protein
marker as well as the spatial dependence that may exist between protein
markers, and we felt that producing similar images measuring the
intensity of the markers and the covariance between the markers would
yield a satisfying result for our project. Additionally, the original
application of IOX in the paper was limited to “a single tissue image
(spot 55A) from patient 28, and consider\[ing\] the 18 most common
protein markers in this tissue” (Peruzzi 2026).

Our goal was to see if we could expand this analysis; our initial desire
was to see how these methods translated to images related to
hepatocellular carcinoma (HCC) (<span class="nocase">Benjamin Ruf et
al.</span> 2023; B. Ruf et al. 2023). However, as discussed in more
detail below, we were ultimately unable to do so due to computaional
limitations and technical issues that were beyond the scope of the
project. As a result, we instead expanded the number of protein markers
and the number of spots being analyzed from the original dataset (C. M.
Schürch et al. 2020). We utilized the r package, spiox, given with the
Peruzzi paper (<https://github.com/mkln/spiox>) and focused on trying to
create a data pipeline in order to analyze more images in a similar
manner. The results and difficulties in doing so will be discussed in
more detail below.

# Results

Retrieving these large cancer imaging datasets, whose total sizes were
875.28GB and 2TB, proved to be more difficult than we initially thought.
Various tutorials exist simply for retrieving TCIA data (see
<https://github.com/kirbyju/TCIA_Notebooks>), none of which worked
without modification on the Great Lakes Cluster or on our own machines.
However, we were ultimately able to submit Slurm scripts on Great Lakes
in order to get the data that we needed after discussions with and help
from Jacob Gladfelter.

## Cell segmentation and related difficulties

We initially retrieved data from the HCC dataset (B. Ruf et al. 2023)
and processed it into a pyramidal multi-channel tiff that could be used
to analyze the protein markers; this is because our initial goal was to
compare an analysis using IOX on the hepatocellular carcinoma dataset to
see if we could compare to their findings about the interaction of tumor
associated macrophages and mucosal-associated invariant T cells in the
invasive margin of HCC. However, we hit a roadblock in doing so because
the spatial modelling technique would require cell-level intensity data
of the markers of interest which we initially thought would be
relatively attainable data. After investigating the papers own pipeline
which proved to be lack luster in its ease of reproducibility, we
attempted to use two generalist models for cell segmentation, namely
“InstanSeg” and “StarDist”. The results were as follows, where the cell
segmentation appears in red.

<img src="../processing/InstanSeg_segmentation.png" alt="" width="50%" /><img src="../processing/star_dist_segmentation.png" alt="" width="50%" />

Both results seemed particularly sparse and insufficient, and/or
non-specific to use for the purposes of our annotations in the “spiox”
model. Additionally, the computation time to segment all of the data we
wished to analyze would have out-scaled the hours and storage we had
available on the cluster. One fundamental difference between this
dataset and the dataset used by Peruzzi is that the CRC dataset focused
on the tumor or tumor invasive front with cell-level data in those
specific regions readily available. For us to accomplish the same
localization of tissue of interest we would have needed to have a
pathologist note sections of each image that had similar tissue
structure and then process the images on cropped subsections of these
marked locations. Proper cell-level marker intensity data ultimately
requires expert knowledge on how the different markers highlight
different cell structures to get good segmentation and an intense
regimen of preprocessing. Other datasets use a nuclear stain like DAPI
or HOECHST and then other cellular membrane markers in combination to
mask different cell types. This is how we attempted to fit the
generalist segmentation masks, however immune cells in particular can
also be incredibly difficult to segment alongside larger tissue
structures like hepatocytes. We came to the conclusion that segmentation
and processing our own dataset was well beyond the scope of this
project, and as a result, we pivoted to our backup plan of using the
same dataset (B. Ruf et al. 2023) as Peruzzi.

## Producing heatmaps and spatial expressions

Our new goal became to produce similar image and heatmap data that
Peruzzi had originally produced but expanded to more spots and protein
markers to see if we could draw any conclusions on protein marker
coexpression and covariance similar to the paper conclusions on cellular
neighborhoods in the tumor invasive front of colorectal cancer patients.
The authors used archived tumor microarrays of the tumor invasive front
of colorectal cancer patients and classified them into two immune
response groups; namely, they either showed a Chron’s like reaction
(CLR) or diffuse inflammatory infiltration (DII). We will show our
heatmaps and spatial expressions for one patient from each of these
groups since the spatial structures that distinguish between these two
response groups are known to be correlated with survival rate
(<span class="nocase">Christian M. Schürch et al.</span> 2020).

Here, we present a heatmap for a CLR patient (patient 11: spot 21) and a
heatmap for a DII patient (patient 2: spot 3).

<img src="./heatmaps/spot_21_A/Sigma_correlation_heatmap.png" alt="" width="50%" /><img src="./heatmaps/spot_3_A/Sigma_correlation_heatmap.png" alt="" width="50%" />

Note that we have abbreviated the protein marker names for clarity,
though we do not anticipate these are readable given the large number of
protein markers. However, it is important to note that the protein
markers appear in different orders in our heatmaps because we have used
the “pheatmap” function in order to cluster protein markers together via
their covariance. Further heatmaps, including with tree structures
illustrating the clustering of different proteins, can be found in
“results/spiox_diagnostics/spot\_#\_A” folders. Importantly though,
these heatmaps reveal interesting ways that the many various proteins
are correlated with one another, and we may compare the groups of
proteins that are highly correlated with one another between the two
different reaction types.

In addition to creating heatmaps that illustrate the spatial correlation
between our various protein markers, we also created images illustrating
how each protein marker is distributed for each patient for the purposes
of qualitative comparison. Here are comparisons of our two patients 21
and 3 (notably of different reaction types) for a specific protein
marker.

<img src="./spatial_expressions/spot_21_A_CD20.png" alt="" width="50%" /><img src="./spatial_expressions/spot_3_A_CD20.png" alt="" width="50%" />

Note that these are binned expressions, i.e. we are taking the mean over
the box and coloring it by the mean (and leaving boxes wihtout the given
protein as whitespace). Similar spatial expressions for each of the 55
proteins in the 4 different spots analyzed can be found in
“results/spiox_diagnostics/spot\_#\_A/spatial_binned_grid_expression.pdf”.
As alluded to previously, the creation of these graphs were inspired by
similar graphs of intensity found in Peruzzi’s paper and are intended to
be used for qualitative comparison. We did not go further into analysis
of the posterior distribution of parameter estimates through back
calculation of the explicit matern kernel parameters and focused on the
vechia approximations from the base model outputs due to time
constraints. Additionally, comparison between patients would be
qualitative as there is currently no method for anchoring tissue
structures between images to allow cross patient inference.

# Conclusions

## Limitations of our methods

We have yet to discuss much of what is going on in the actual
calculation of the IOX models in Peruzzi’s method, but understanding the
fundamental concepts of a Gaussian process (GP) and the corresponding
GP-IOX that Peruzzi defines was important for understanding how to use
the “spiox” function. To fit the model that Peruzzi provides, he is
using Markov Chain Monte Carlo (MCMC) methods to perform parameter
estimation. Importantly for our computations, we needed to provide
initial parameter values for variables $\phi_j$, $\nu_j$, and
$\tau_j^2$, and the quality of our model improved as these parameters
converged for different Markov chains.The files labelled
“all_protein_traceplots.pdf” in the
“results/spiox_diagnostics/spot\_#\_A” folders show how the parameters
change over the iterations for three different Markov chains. Each page
of the pdf is showing the parameters for one protein in the given spot.
However, we ultimately had a number of protein markers among our 4 spots
that did not have ideal convergence when run with 1,000 iterations, and
given more time, we may have improved this in a number of ways.

In order to make our computations doable in a more reasonable time, we
told the model that it could fix the parameter $\nu$ at its default
value of 0.5. This is considered a “smoothness parameter”, and given the
cell data can be noisy, this likely was a quite limiting choice.
Mathematically speaking, we were replacing the more general choice of a
Matérn kernel in the paper for an exponential kernel, which again limits
the flexibility of the model. For spot 21A however, we did run a model
with varying $\nu_j$ and with 5000 iterations on 18 protein markers, and
this did appear to provide noticeably better convergence. However, to
get three chains for this one model we had to run it locally for around
4 hours. We had to run all models locally in the end because the built
in thread management in the spiox package seems to conflict with the
Great Lake compute nodes, leading to longer compute times even though
the compute nodes have 3 times the threads available. Ideally, being
able to run our analysis with a varying $\nu$ parameter, more iterations
for the Markov chains, and run for the same 18 marker subset on each of
the 4 spots, we would likely have observed better convergence overall.

Additionally, another future direction to improve these results may have
been to include more subject-specific knowledge to improve our model
fit. Beyond obtaining further annotations tailored to our goals from an
expert as we alluded to in an earlier section, we also could have
considered using annotations for cellular neighborhoods that Schürch et
al. used for cellular neighborhoods (<span class="nocase">Christian M.
Schürch et al.</span> 2020). This likely would have been doable if this
had been our initial goal at the outset of the project.

## What we learned

Unsurprisingly, one of our main takeaways from this project is how
difficult image data can be to deal with, from a statistical and a
computational perspective. Simply obtaining the data from TCIA took
substantial work, and analyzing a single image took hours at a time to
produce our basic heatmaps and spatial expressions. Additionally, we
learned a fair amount concerning spatial modelling, such as what a
Gaussian process is and what a Matérn kernel is. We also felt that the
process of using code and data that researchers have created for their
papers was instructive, especially as both of us are interested in
further pursuing research related to cancer or spatial methods.

## Project Disclosures

The primary use of AI was in creating the file
“multi_chain_diagnostics.R”. This file was originally generated by
GPT-6.1-Sol and was used to generate plots helping us analyze model
convergence. Additionally, AI assisted us in other minor ways such as in
debugging errors when trying to create our data pipeline from the Cancer
Imaging Archive.

Zack contributed to the initial brainstorming of project, exploring
alternative questions and datasets, delving into ways to creating our
data pipeline based on tutorials from the Cancer Imaging Archive,
helping shape the scope of the project and its proposal, and taking lead
on the initial write-up of the final submission. Due to a family
emergency, he was unavailable for much of the actual computational work.

Ben contributed by figuring out the TCIA cli issue for actually
receiving image data on the cluster, working out the image processing
and segmentation pipeline up to the point of transitioning to
pre-processed cell level CRC data, the main spiox model running,
reviewing and editing the diagnostics scripts, and editorial input on
the final report.

# References

<div id="refs" class="references csl-bib-body hanging-indent">

<div id="ref-peruzzi2026paper" class="csl-entry">

Peruzzi, Michele. 2026. “Inside-Out Cross-Covariance for Spatial
Multivariate Data.” *Journal of the American Statistical Association*,
1–14.

</div>

<div id="ref-ruf2023data" class="csl-entry">

Ruf, B., M. Bruhns, S. Babaei, et al. 2023. *Highly Multiplexed
Spatially Resolved Immune Cell Atlas of Hepatocellular Carcinoma (CODEX
Imaging of HCC)*. The Cancer Imaging Archive.
<https://doi.org/10.7937/BH0R-Y074>.

</div>

<div id="ref-ruf2023paper" class="csl-entry">

<span class="nocase">Ruf, Benjamin, Matthias Bruhns, Sepideh Babaei, et
al.</span> 2023. “Tumor-Associated Macrophages Trigger MAIT Cell
Dysfunction at the HCC Invasive Margin.” *Cell* 186 (17): 3686–705.

</div>

<div id="ref-schurch2020data" class="csl-entry">

Schürch, C. M., S. Bhate, G. Barlow, et al. 2020. *High-Dimensional
Imaging of Colorectal Carcinoma and Other Tumors with 50+ Markers*. The
Cancer Imaging Archive. <https://doi.org/10.7937/TCIA.2020.FQN0-0326>.

</div>

<div id="ref-schurch2020paper" class="csl-entry">

<span class="nocase">Schürch, Christian M, Salil S Bhate, Graham L
Barlow, et al.</span> 2020. “Coordinated Cellular Neighborhoods
Orchestrate Antitumoral Immunity at the Colorectal Cancer Invasive
Front.” *Cell* 182 (5): 1341–59.

</div>

</div>
