## v2026.12.29 (2026-12-29)

### Fix

- sample_term_scores() with term_type='fscore' now uses the ignore_exp parameter. Previously it was silently not used, and annotations from all experiments were included. NOTE: this can change the results of plot_term_pcoa(..., term_type='fscore'), since by default (ignore_exp=True) it now ignores the annotations of the current experiment

### Docs

- Functions passing **kwargs to other dbbact-calour functions (i.e. enrichment(), plot_term_pcoa(), add_all_annotations_to_exp()) now list all the supported parameters. The descriptions are filled automatically (using docrep) from the function receiving them
- Fix misspelled parameter names in the docs (get_contaminant, ignore_exp, min_term_score, use_term_pairs)

## v2026.12.25 (2026-12-25)

### Fix

- Annotation details whose ontology term has an empty name in dbBact (e.g. chebi:18248) now use the term's ontology id as the term name, and empty names are removed from the annotation parents. Previously the enrichment analysis treated the empty string as a real term (shown as an empty or "LOWER IN " term)
- The enrichment term list logs a warning for an empty term instead of printing "EMPTY????"

## v2026.12.20 (2026-12-20)

### Feat

- DBBact() accepts username and password parameters, and **kwargs (the other calour config file section keys calour passes, i.e. module_name - currently not used). Explicit dburl / web_interface / username / password parameters now take precedence over the [dbbact] section of the calour config file (previously the config file value overrode dburl / web_interface). Together with calour passing the database config section keys to the constructor, this enables using a database section other than [dbbact] (i.e. [dbbactv2]) with its own server and user
- The per-experiment annotation cache is stored in exp.databases[dbname] (dbname is the calour database name / config section name passed by calour, default 'dbbact') instead of always exp.databases['dbbact'], so using two dbBact servers (i.e. dbbact and dbbactv2) on the same experiment does not mix their annotations
- test_version accepts a str ('yes'/'true'/'1'/'on' are True) so it can be set from the calour config file

## v1.15.0 (2023-04-19)

### Fix
- Add support for random_seed in sample_enrichment() function

## v1.12.0 (2022-05-30)

### Feat

- Add the plot_term_pcoa() function for plotting dbBact terms based PCA

## v1.11.0 (2021-08-25)

### Feat

- Added sample_to_many_enrich() to identify features enriched in one set of samples (even one sample) compared to another set of samples

### Fix

- **requirements.txt**: add requests to requirements so importing dbbact-calour will work

## v1.10.1 (2021-08-12)

### Fix

- fix deepcopy in enrichment()

## v1.10.0 (2021-08-11)

### Feat

- Add support for "parentterm" term_type in enrichment()

## v1.9.0 (2021-07-25)

### Feat

- change to ontology term_id based annotations in add annotation gui

## v1.8.0 (2021-06-23)

### Feat

- Add annotationid to annotation enrichemnt analysis

### Fix

- fix load message for adding dbbact terms
- remove debug prints

## v1.7.0 (2021-05-28)

### Feat

- Fix enrichment so replicates results across runs with same random_seed

### Fix

- change print to logger.debug

## v1.6.0 (2021-05-26)

### Feat

- update label in venn diagram to show corrent number if clipped at max_size

## v1.5.1 (2021-05-20)

### Fix

- remove old code for background enrichment

## v1.5.0 (2021-05-20)

### Feat

- add background enrichment support

## v1.4.0 (2020-12-27)

### Feat

- update term heatmap colormap

### Fix

- update term heatmap to show by default the annotation

## v1.3.0 (2020-12-27)

### Feat

- Add UI for term enrichment method

## v1.2.0 (2020-12-18)

### Feat

- add fscore option and set fscore as default for ca.add_terms_to_features()
- add sample_term_scores() method and update rank_enrichment() and sample_enrichment() to use it
- add set_log_level() to DBBact class

### Refactor

- **DBBact**: move calculation of recall/precision etc. out of wordcloud function to get_wordcloud_stats

## v1.1.1 (2020-12-02)

### Fix

- **DBBact**: fix error in rank_enrichment

## v1.1.0 (2020-12-02)

### Feat

- **DBBact**: add rank_enrichment() to identify terms correlated with some per-feature stat

## v1.0.4 (2020-12-02)

### Fix

- remove docs for smaller install

## v1.0.3 (2020-12-02)

### Fix

- fix DBBact import in __init__.py

## v1.0.2 (2020-12-01)

### Refactor

- add github workflows for automatic release and publish

## v1.0.1 (2020-12-01)

### Refactor

- Start semantic versioning
## v1.12.0 (2022-05-30)

### Feat

- Add the plot_term_pcoa() function for plotting dbBact terms based PCA

## v1.11.0 (2021-08-25)

### Feat

- Added sample_to_many_enrich() to identify features enriched in one set of samples (even one sample) compared to another set of samples

### Fix

- **requirements.txt**: add requests to requirements so importing dbbact-calour will work

## v1.10.1 (2021-08-12)

### Fix

- fix deepcopy in enrichment()

## v1.10.0 (2021-08-11)

### Feat

- Add support for "parentterm" term_type in enrichment()

## v1.9.0 (2021-07-25)

### Feat

- change to ontology term_id based annotations in add annotation gui

## v1.8.0 (2021-06-23)

### Feat

- Add annotationid to annotation enrichemnt analysis

### Fix

- fix load message for adding dbbact terms
- remove debug prints

## v1.7.0 (2021-05-28)

### Feat

- Fix enrichment so replicates results across runs with same random_seed

### Fix

- change print to logger.debug

## v1.6.0 (2021-05-26)

### Feat

- update label in venn diagram to show corrent number if clipped at max_size

## v1.5.1 (2021-05-20)

### Fix

- remove old code for background enrichment

## v1.5.0 (2021-05-20)

### Feat

- add background enrichment support

## v1.4.0 (2020-12-27)

### Feat

- update term heatmap colormap

### Fix

- update term heatmap to show by default the annotation

## v1.3.0 (2020-12-27)

### Feat

- Add UI for term enrichment method

## v1.2.0 (2020-12-18)

### Feat

- add fscore option and set fscore as default for ca.add_terms_to_features()
- add sample_term_scores() method and update rank_enrichment() and sample_enrichment() to use it
- add set_log_level() to DBBact class

### Refactor

- **DBBact**: move calculation of recall/precision etc. out of wordcloud function to get_wordcloud_stats

## v1.1.1 (2020-12-02)

### Fix

- **DBBact**: fix error in rank_enrichment

## v1.1.0 (2020-12-02)

### Feat

- **DBBact**: add rank_enrichment() to identify terms correlated with some per-feature stat

## v1.0.4 (2020-12-02)

### Fix

- remove docs for smaller install

## v1.0.3 (2020-12-02)

### Fix

- fix DBBact import in __init__.py

## v1.0.2 (2020-12-01)

### Refactor

- add github workflows for automatic release and publish

## v1.0.1 (2020-12-01)

### Refactor

- Start semantic versioning
