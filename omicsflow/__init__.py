"""OmicsFlow: one command from bulk RNA-seq to a deliverable result package.

The package is deliberately thin. The heavy lifting is borrowed (nf-core/rnaseq upstream,
PyDESeq2 for differential expression, gseapy for enrichment, Jinja2 for the report); what
lives here is the input layer, the delivery layout, the Chinese report layer and the
one-command entry point.
"""

__version__ = "0.1.0"
