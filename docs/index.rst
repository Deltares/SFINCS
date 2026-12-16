.. SFINCS documentation master file, created by
   sphinx-quickstart on Tue Jun 13 09:56:18 2017.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

Welcome to SFINCS's documentation!
==================================

**What is SFINCS?**

SFINCS is a super-fast open-source flood model developed at Deltares. 
It enables rapid simulation of storm surge, riverine (fluvial) flooding, rainfall-run-off (pluvial), and wave-driven flooding at scales from national and regional to local.
Designed to run in minutes instead of days, SFINCS supports scenario testing, operational forecasting, and climate adaptation planning worldwide. 

.. raw:: html

   <video width="800" style="max-width: 100%; height: auto;" controls autoplay loop muted playsinline>
     <source src="_static/sfincs_2026.02_release_3d.mp4" type="video/mp4">
   </video>
   <p><em>The SFINCS logo flooding on a quadtree mesh, simulated with SFINCS (v2.5.0 Hautacam release).</em></p>

**Where is SFINCS applied?**

SFINCS has been applied around the world in the countries shown below, as reported in news items, international projects, papers and conference abstracts.
Click a country for links to model applications:

.. To add a country to the map, edit docs/_static/sfincs_map/applications.json (ISO 3166 alpha-3 codes).
   When you change map.js or map.css, raise the ?v= number on both lines below, so browsers
   do not combine this page with an older cached copy of those files.

.. only:: html

   .. raw:: html

      <link rel="stylesheet" href="_static/sfincs_map/map.css?v=2">
      <div id="sfincs-map" data-base="_static/sfincs_map/"></div>
      <script src="https://unpkg.com/d3@7.9.0/dist/d3.min.js"></script>
      <script src="_static/sfincs_map/map.js?v=2"></script>

   Interactive overview of countries globally where SFINCS has been used. 

.. only:: latex

   .. figure:: ./figures/Countries_covered_by_SFINCS_models.png
      :width: 600px
      :align: center

      Overview of countries globally where SFINCS has been used, including all SIDS

**Acknowledge our efforts when using SFINCS for your own work**

When using SFINCS in your research or projects, please cite the relevant papers and the DOI of the release you used, and acknowledge Deltares, HydroMT-SFINCS, SFINCS and its open-source community.
SFINCS is brought to you by the collaborative efforts of the Deltares team and the wider SFINCS and HydroMT-SFINCS open-source, open-access community.
Developing excellent software takes significant time, effort and funding from Deltares and its partners.

We greatly appreciate any acknowledgement and support from the community when using SFINCS in your work.
By doing research and projects together, involving us in papers and research proposals, getting help through SFINCS service contracts, following training courses, sharing bug fixes and improvements – we all benefit and contribute to the continued development and success of SFINCS.
We thank all contributors and users for their support and engagement with SFINCS, and we are very busy fulfilling our ambition:
**Making the best, fit-for-purpose, fast open-source compound flood model – in the world!**

**Open source & licensing:** 

The SFINCS source code is released under the GNU GPL v3.0 licence. You can:

* Download pre-compiled executables (e.g. for Windows) under a freeware licence from the Deltares download portal: https://download.deltares.nl/sfincs 

* Access the full source code on GitHub and compile for your platform (Linux, HPC, etc.): https://github.com/Deltares/SFINCS

* Modify or extend the code, subject to GPL v3.0 terms. For more information on compiling, see the instructions in this manual under 'Getting started'. 
  
**Support & services from Deltares:**

While basic user help is provided free of charge, Deltares also offers structured Support Packages to help organisations get the most out of SFINCS.
These packages (e.g. Basic and Advanced) include guaranteed support hours, faster response times, consulting and configuration help, model setup, etc.
For more, see 'Support Packages' or contact software@deltares.nl.

.. figure:: ./figures/SFINCS_banner_floodadapt_style.png
   :width: 800px
   :align: center

   
**Scientific foundation and model adoption:**

SFINCS has been widely validated and applied in numerous scientific studies and practical applications worldwide.
The model has been adopted by the scientific community: the main SFINCS publications, listed below for reference, have reached 240+ citations.
SFINCS has also been adopted by practitioners for flood risk assessment, emergency planning, and climate adaptation strategies, with 2000+ downloads of the SFINCS executable and counting...

Key publications:

* Introduction and validation of SFINCS: Leijnse, T., van Ormondt, M., Nederhoff, C.M., van Dongeren, A. (2021). Modeling compound flooding in coastal systems using a computationally efficient reduced-physics solver: including fluvial, pluvial, tidal, wind- and wave-driven processes. Coastal Engineering, 163, 103796. DOI: 10.1016/j.coastaleng.2020.103796

* Introduces subgrid enhancements: van Ormondt, M., Leijnse, T., de Goede, R., Nederhoff, C.M., and van Dongeren, A. (2025). Subgrid corrections for the linear inertial equations of a compound flood model – a case study using SFINCS 2.1.1 Dollerup release, Geosci. Model Dev., 18, 843–861, https://doi.org/10.5194/gmd-18-843-2025

**Quick overview of the online manual:**

* For a background on SFINCS, application areas, international projects and publications, see "Introduction" in this manual.

* For a background on recent developments and new features in SFINCS, see "Developments" in this manual.

* For answers to practical questions on how to start using SFINCS, see "Getting started" in this manual.

* The main user manual section continues with guidance on model setup, input parameters, output formats, and advanced features such as compiling and customising SFINCS. 

**More info and collaborating:**

* For more general information about SFINCS and Deltares, see: https://deltares.nl/en/software/sfincs/

* To collaborate or raise possible issues with the latest version of the model, see: https://github.com/Deltares/SFINCS/issues 

* To collaborate or raise possible issues with the Python model building tool HydroMT-SFINCS, see: https://github.com/Deltares/hydromt_sfincs/issues

**Contact:** 

Mail sfincs@deltares.nl for questions that are not yet answered by this documentation.
   
Acknowledgements
================

SFINCS is developed at Deltares and was initiated by Maarten van Ormondt.
This documentation is developed and maintained by Tim Leijnse and Roel de Goede.
The SFINCS team also includes Koen van Asselt, Tycho Bovenschen, Ap van Dongeren, and Kees Nederhoff.

.. figure:: ./figures/SFINCS_logo.png
   :width: 300px
   :align: center

.. toctree::
   :maxdepth: 3
   :hidden:   
   :caption: Introduction:
   
   overview

.. toctree::
   :maxdepth: 3
   :hidden:   
   :caption: Developments:
   
   developments

.. toctree::
   :maxdepth: 3   
   :hidden:
   :caption: Getting started:
   
   example   

.. toctree::
   :maxdepth: 3
   :hidden:
   :caption: User manual:

   input
   input_quadtree
   input_forcing
   input_structures
   input_nonhydrostatic

.. toctree::
   :maxdepth: 3   
   :hidden:
   :caption: Input parameters and files:
   
   parameters   

.. toctree::
   :maxdepth: 3   
   :hidden:
   :caption: Model output and messages:
   
   output   
