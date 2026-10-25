""" "
README.md
"""

import os
import sys

sys.path.insert(0, os.path.abspath("."))
# -- Project Information----------------------------------
project = "nrgplusplus"
copyright = "2017-2023, Saurabh Pradhan"
author = "Saurabh Pradhan"


# -- General configuration ---------------------------------------------------

# If your documentation needs a minimal Sphinx version, state it here.
needs_sphinx = "4.5"


# The `extensions` list should already be in here from `sphinx-quickstart`
extensions = [
    # there may be others here already, e.g. 'sphinx.ext.mathjax'
    "breathe",
    "exhale",
    # inbuilt extensions
    # "sphinx.ext.autodoc",
    # "sphinx.ext.autosectionlabel",
    # "sphinx.ext.autosummary",
    # "sphinx.ext.coverage",
    # "sphinx.ext.extlinks",
    # "sphinx.ext.graphviz",
    # "sphinx.ext.imgconverter",
    # "sphinx.ext.inheritance_diagram",
    # "sphinx.ext.intersphinx",
    # "sphinx.ext.linkcode",
    # "sphinx.ext.napoleon",
    # "sphinx.ext.todo",
    # "sphinx.ext.viewcode",
    "myst_parser",
]

# Setup the breathe extension
breathe_projects = {"nrgplusplus": "../build/_doxygen/xml"}
breathe_default_project = "nrgplusplus"

# Configure Breathe to handle Doxygen @code blocks properly
breathe_domain_by_extension = {
    "h": "cpp",
    "hpp": "cpp",
    "cpp": "cpp",
    "c": "c",
}
breathe_domain_by_file_pattern = {
    "*.hpp": "cpp",
    "*.cpp": "cpp",
    "*.h": "cpp",
    "*.c": "c",
}

# Configure code block handling to strip Doxygen @code markers
breathe_strip_code_block = True
breathe_use_code_block_directive = True
breathe_code_block_language_replacements = {
    "cpp": "cpp",
    "c": "c",
    "python": "python",
    "bash": "bash",
    "verbatim": "cpp",  # Handle @verbatim blocks as C++ code
}

# Do not scan the secondary exhale generated source tree, generated build output,
# or example README files that are intentionally included elsewhere.
exclude_patterns = [
    "source/api/**",
    "_build/**",
    "examples/**/readme.md",
    "examples/**/todo.md",
]

# Setup the exhale extension
exhale_args = {
    # These arguments are required
    "containmentFolder": "./api",
    "rootFileName": "library_root.rst",
    "doxygenStripFromPath": "../nrgcore/include",
    # Heavily encouraged optional argument (see docs)
    "rootFileTitle": "Library API",
    # Suggested optional arguments
    "createTreeView": True,
    # TIP: if using the sphinx-bootstrap-theme, you need
    # "treeViewIsBootstrap": True,
    "exhaleExecutesDoxygen": True,
    "exhaleDoxygenStdin": "INPUT = ../nrgcore/include",
    "pageLevelConfigMeta": ":github_url: https://github.com/srbhp/nrgplusplus",
}

# Tell sphinx what the primary language being documented is.
primary_domain = "cpp"

# Tell sphinx what the pygments highlight language should be.
highlight_language = "cpp"

# Suppress specific highlighting warnings
suppress_warnings = [
    "misc.highlighting_failure",
]

# -- Options for HTML output -------------------------------------------------

# [[[ begin theme marker ]]]
# The name of the Pygments (syntax highlighting) style to use.
# `sphinx` works very well with the RTD theme, but you can always change it
pygments_style = "sphinx"

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = "pydata_sphinx_theme"
html_theme_options = {
    "header_links_before_dropdown": 4,
    "icon_links": [
        {
            # Label for this link
            "name": "GitHub",
            # URL where the link will redirect
            "url": "https://github.com/srbhp/nrgplusplus",  # required
            # Icon class (if "type": "fontawesome"), or path to local image (if "type": "local")
            "icon": "fa-brands fa-square-github",
            # The type of image to be used (see below for details)
            "type": "fontawesome",
        }
    ],
}


# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ["_static"]
html_css_files = ["custom.css"]
# [[[ end theme marker ]]]

rst_epilog = ".. |theme| replace:: ``{0}``".format(html_theme)
