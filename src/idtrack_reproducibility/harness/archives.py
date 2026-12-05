"""Ensembl's archive site of each release (https://www.ensembl.org/info/website/archives/index.html): the host
`https://<site>.archive.ensembl.org` serves the release's BioMart and website. Kept apart from the fetchers that
read it, so that a step which only needs a release's site does not depend on a fetcher's code."""

ARCHIVE = {116: "jun2026", 115: "sep2025", 114: "may2025", 113: "oct2024", 112: "may2024", 111: "jan2024",
           110: "jul2023", 109: "feb2023", 108: "oct2022", 107: "jul2022", 106: "apr2022", 105: "dec2021",
           104: "may2021", 103: "feb2021", 102: "nov2020", 101: "aug2020", 100: "apr2020", 99: "jan2020",
           98: "sep2019", 97: "jul2019", 96: "apr2019", 95: "jan2019", 94: "oct2018", 93: "jul2018", 92: "apr2018",
           91: "dec2017", 90: "aug2017", 89: "may2017", 88: "mar2017", 87: "dec2016", 86: "oct2016", 85: "jul2016",
           84: "mar2016", 83: "dec2015", 82: "sep2015", 81: "jul2015", 80: "may2015", 79: "mar2015", 78: "dec2014",
           77: "oct2014", 76: "aug2014", 75: "feb2014", 74: "dec2013", 67: "may2012", 54: "may2009"}
