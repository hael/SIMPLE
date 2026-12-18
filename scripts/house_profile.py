"""house_profile.py -- what the shared checks of scripts/house/ need to know about SIMPLE alone."""

PROJECT = 'SIMPLE'
MASTER_NAME = 'SIMPLE'
# this repository holds the master copy of scripts/house/
MASTER = True
# the folders whose Fortran sources the shared checks read; src/extlibs is never read
FORTRAN_DIRS = ['src', 'production', 'scripts']
# a source whose path matches one of these is test code: it may import anything and export as it likes
TEST_CODE = [r'_tester\.f90$', r'(^|/)simple_test_[^/]*$', r'/test/', r'/simple_test/']
# folders whose modules export all they hold: constants and behaviourless types, and the umbrellas
PUBLIC_BY_DEFAULT = ['src/defs', 'src/main/apis']
# entries at the top of docs/ beside those of the documentation policy: what MkDocs needs
DOCS_EXTRA = ['installation.md', 'assets', 'javascripts', 'stylesheets']
# what a page for people does not say, (name, expression): human_docs reads docs/, and the docs site's checker
# (.github/skills/simple-docs-site/scripts/check_docs_site.py) README.md. SIMPLE is installed from master, so release
# 3's version is not offered; Pixi installs from conda-forge, so no page sends a reader to Conda or Mamba; the
# repository is hael/SIMPLE-Cryo, and the old name in a link or a clone breaks when GitHub stops redirecting it; the
# preprint on SIMPLE as a methods environment (SSRN 6234381) was never published and is neither linked nor cited;
# coarrays are not offered to users, so no page names them.
HUMAN_LABELS = [
    ('release3', r'\bv3\.0\b|\b3\.0\.0\b|\bv3b\d+\b'),
    ('conda', r'(?i)\b(?:ana|mini)?conda\b(?!-forge)|\b(?:micro)?mamba\b'),
    ('old-name', r'\bhael(?:/|\.github\.io/)SIMPLE(?![\w-])'),
    ('unpublished', r'(?i)ssrn\.?6234381|\b6234381\b'),
    ('coarray', r'(?i)\bco-?arrays?\b'),
]
# the prefix of the skill names, the documents whose `simple-...` must be skills, and names that look like one
PREFIX = 'simple'
ROUTING = ['CLAUDE.md', 'AGENTS.md', '.github']
NOT_SKILLS = []
# the checks of this repository alone (modules of scripts/checks/), after the shared ones; and those run on request
LOCAL = ['test_registry', 'flex_dag', 'final_rec_cleanup', 'cli_chain', 'mlx_seam']
ON_REQUEST = ['ctest_budget']

# the import tiers, bottom to top: (name, what it holds, its folders)
TIERS = [
    ('foundation', 'constants, text, files, arithmetic, processes: nothing of cryo-EM',
     ['src/defs', 'src/fileio', 'src/utils/text', 'src/utils/math', 'src/utils/structs', 'src/utils/parallel',
      'src/utils/runtime', 'src/utils/comm', 'src/utils/testing']),
    ('primitives', 'images, orientations, the CTF, optimizers: the objects of cryo-EM, whatever run they are in',
     ['src/main/image', 'src/main/image_processing', 'src/main/interp', 'src/main/ori', 'src/main/ctf', 'src/main/opt',
      'src/main/quality', 'src/main/mlx', 'src/utils/filter']),
    ('run state', 'what a run holds: the project, the command line and parameters, the queue, the GUI records',
     ['src/main/project', 'src/main/star', 'src/main/params', 'src/main/ui', 'src/utils/gui', 'src/utils/qsys',
      'src/utils/persistent_worker']),
    ('methods', 'the numerical work on the data, whatever workflow asks for it',
     ['src/main/pftc', 'src/main/cftc', 'src/main/volume', 'src/main/nu_filt', 'src/main/class', 'src/main/sigma2',
      'src/main/motion', 'src/main/preprocess', 'src/main/pick', 'src/main/cavg_quality', 'src/main/learn',
      'src/main/nano', 'src/main/flex', 'src/main/builder', 'src/utils/clustering']),
    ('workflows', 'how a run proceeds: strategies, stage controllers, the stream, what a step needs of the node',
     ['src/main/strategies', 'src/main/solve', 'src/main/refine3D', 'src/main/sieve', 'src/main/stream',
      'src/main/resources']),
    ('programs', 'what the user starts: commanders, routers, the viewer, the executables',
     ['src/main/commanders', 'src/main/exec', 'src/main/gtk', 'production']),
]
UMBRELLAS = 'src/main/apis'

# module -> (tier, reason): a module whose place in the tiers is not its folder's
MODULES = {
    'simple_commander_base': ('workflows', 'the abstract interface of a command: a workflow takes one as a dummy'),
    'simple_flex_pca_application': ('workflows', 'the run of flex_pca; its records and stages are methods'),
    'simple_flex_pca_project_gateway': ('workflows', 'the project steps of the flex_pca run'),
    'simple_flex_pca_state_service': ('workflows', 'the reconstructions of the flex_pca run'),
    'simple_starfile_wrappers': ('foundation', 'the C binding of the STAR file library: it knows no project'),
}

# (importing module, imported module) -> what removes the import
_RUN = 'move the body of the command to a run_<x>(cline) beside its strategy and call that'
FROZEN = {
    ('simple_calc_pspec_strategy', 'simple_commanders_euclid_distr'): _RUN + ' (calc_pspec_assemble)',
    ('simple_ctf_estimate_iter', 'simple_parameters'): 'iterate takes the search limits and switches it reads, not the parameters',
    ('simple_fractionate_model_strategy', 'simple_commanders_mkcavgs'): _RUN + ' (make_cavgs)',
    ('simple_fractionate_model_strategy', 'simple_commanders_resolest'): _RUN + ' (fsc_area_score)',
    ('simple_gui_project_builder', 'simple_motion_gain_helpers'): 'read the movie frames through a routine of image_processing',
    ('simple_image_msk', 'simple_parameters'): 'the mask settings it copies from the parameters become its argument',
    ('simple_imgarr_utils', 'simple_sp_project'): 'read_cavgs_into_imgarr takes the stack and the mask, or moves to project',
    ('simple_parameters', 'simple_atoms'): 'the element names and parse_element_list belong in simple_defs_atoms',
    ('simple_pcg_solver', 'simple_memory_monitor'): 'mem_monitor_init takes the interval, not the command line; then the monitor '
                                                    'is foundation',
    ('simple_pick_strategy', 'simple_commanders_cavgs'): _RUN + ' (cluster_cavgs)',
    ('simple_procimgstk', 'simple_sp_project'): 'the selections that read the particle rows of a project move to project',
    ('simple_ptcl_sieve2', 'simple_commanders_class_student'): 'the defaults the commanders set move into run_learn_class_student '
                                                               'and run_predict_classes',
    ('simple_ptcl_sieve2', 'simple_commanders_mkcavgs'): _RUN + ' (make_cavgs)',
    ('simple_ptcl_sieve2', 'simple_commanders_refine2d'): _RUN + ' (refine2D)',
    ('simple_ptcl_sieve2', 'simple_commanders_solve2d'): _RUN + ' (solve2D)',
    ('simple_refine2d_strategy', 'simple_commanders_imgops'): _RUN + ' (scale)',
    ('simple_refine2d_strategy', 'simple_commanders_mkcavgs'): _RUN + ' (make_cavgs)',
    ('simple_refine3d_flex_init', 'simple_commanders_flex_pca'): _RUN + ' (flex_pca)',
    ('simple_solve3d_utils', 'simple_commanders_volops'): _RUN + ' (symmetrize_map)',
}
