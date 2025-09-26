
# README.md

## Project Information
- **Title:** The number, taxonomic origins and relative abundance of MAGs  
- **Author:** Nweze Julius  
- **Date:** 2025-09-21  

## Overview
This repository contains R scripts and data for analyzing metagenome-assembled genomes (MAGs), their taxonomic origins, relative abundance, and novelty across plant species (*Typha latofiola* and *Juncus balticus*), water types (ROW and OSPW), and time points (6, 19, 40, 60 and 89 days).  

## Table of Contents
1. [Setup](#setup)  
   - [Required R Packages](#required-r-packages)  
   - [Installation](#installation)  
2. [Data](#data)  
   - [Input Files](#input-files)  
   - [Output Files](#output-files)  
3. [Analysis Workflow](#analysis-workflow)  
   - [Unmapped Reads](#unmapped-reads)  
   - [MAG Abundance and Metadata](#mag-abundance-and-metadata)  
   - [ITOL Abundance Tables](#itol-abundance-tables)  
   - [Number of MAGs](#number-of-mags)  
     - [Overall](#overall)  
     - [Phylum Level](#phylum-level)  
     - [Family Level](#family-level)  
   - [Relative Abundance](#relative-abundance)  
     - [Phylum Level](#relative-abundance-at-phylum-level)  
     - [Family Level](#relative-abundance-at-family-level)  
   - [Novelty Analysis](#novelty-analysis)  
     - [Genus Level Novelty](#genus-level-novelty)  
     - [Species Level Novelty](#species-level-novelty)  
     - [Phylum Distribution of Novel MAGs](#phylum-distribution-of-novel-mags)  
4. [Figures](#figures)  
5. [Reproducibility](#reproducibility)  

## Setup

### Required R Packages
- devtools  
- tidyverse  
- vegan  
- ggplot2  
- kableExtra  
- rstatix  
- and others (see script for full list)  

### Installation
All required packages are installed and loaded automatically at the beginning of the RMarkdown file.  

## Data

### Input Files
- `Exp3_MG_coverm_merged.ods` – MAG abundance data  
- `Metadata_MG.ods` – Sample metadata  
- `bins_summary.ods` – Bin summary and novelty metadata  

### Output Files
- Processed CSV tables  
- Plots in `Figures/` directory  
- ITOL-compatible abundance tables in `ITOL/` directory  

## Analysis Workflow

### Unmapped Reads
- Load and merge unmapped reads  
- Plot unmapped reads relative abundance  

### MAG Abundance and Metadata
- Merge MAGs with sample metadata and bin summaries  

### ITOL Abundance Tables
- Generate abundance tables formatted for iTOL  

### Number of MAGs

#### Overall
- Count MAGs across plants, water types, and time  

#### Phylum Level
- Count MAGs grouped by phylum  

#### Family Level
- Count MAGs grouped by family (filter `n > 5`)  

### Relative Abundance

#### Relative Abundance at Phylum Level
- Calculate and plot % relative abundance of MAGs across phyla  

#### Relative Abundance at Family Level
- Calculate and plot % relative abundance of top families  

### Novelty Analysis

#### Genus Level Novelty
- Count and visualize novel vs. known genera  

#### Species Level Novelty
- Count and visualize novel vs. known species  

#### Phylum Distribution of Novel MAGs
- Distribution of species-level novel MAGs across phyla  

## Figures
All figures are saved in the `Figures/` directory in `.svg` format.  

## Reproducibility
- R version: 4.3.3  
- Operating system: Unix/Linux  
- Ensure all input `.ods` files are available before running scripts.  
