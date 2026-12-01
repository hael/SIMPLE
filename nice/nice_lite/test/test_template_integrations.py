import re
from html.parser import HTMLParser
from pathlib import Path
from types import SimpleNamespace

from django.test import SimpleTestCase
from django.template.loader import render_to_string
from django.urls import reverse


_VOID_TAGS = frozenset((
    "area", "base", "br", "col", "embed", "hr", "img", "input", "link", "meta", "source", "track", "wbr",
))


def _parsed_tags(html):
    """Return the elements of rendered HTML in document order, parsed with html.parser.

    Each element has ``tag``, ``attrs`` (a dict; a bare attribute maps to None),
    ``children`` (its child elements) and ``text`` (the text it contains). Script
    and style bodies stay text, so an attribute named inside an inline script is
    not counted as an element.
    """
    class _Collector(HTMLParser):
        def __init__(self):
            super().__init__(convert_charrefs=True)
            self.elements = []
            self.open_elements = []

        def handle_starttag(self, tag, attrs):
            element = SimpleNamespace(tag=tag, attrs=dict(attrs), children=[], text="")
            if self.open_elements:
                self.open_elements[-1].children.append(element)
            self.elements.append(element)
            if tag not in _VOID_TAGS:
                self.open_elements.append(element)

        def handle_endtag(self, tag):
            for index in range(len(self.open_elements) - 1, -1, -1):
                if self.open_elements[index].tag == tag:
                    del self.open_elements[index:]
                    break

        def handle_data(self, data):
            for element in self.open_elements:
                element.text += data

    collector = _Collector()
    collector.feed(html)
    collector.close()
    return collector.elements


class TemplateIntegrationTests(SimpleTestCase):
    @staticmethod
    def _read_template(relative_path):
        base_dir = Path(__file__).resolve().parents[1]
        template_path = base_dir / "templates" / relative_path
        return template_path.read_text(encoding="utf-8")

    def test_shared_2d_class_view_sorts_final_stage_by_resolution_on_load(self):
        viewer = self._read_template("includes/_cls2D_viewer.html")

        self.assertIn("const sortClsByResolution = (scope) => {", viewer)
        self.assertIn(
            'templates.sort((a, b) => '
            'getNumber(a, "res") - getNumber(b, "res"));',
            viewer,
        )
        self.assertIn("sortClsByResolution(getActiveClsScope());", viewer)
        self.assertIn("const finalStage = stageGroups.at(-1);", viewer)
        self.assertIn("sortClsByResolution(finalStage || slider);", viewer)
        self.assertNotIn("stageGroups.forEach(sortClsByResolution);", viewer)

    def test_2d_class_display_filters_exclude_selection_overlays(self):
        shared_tile = self._read_template("includes/_cls2D_selection_element.html")
        sieve = self._read_template("nice_stream/zoomsieveparticles.html")
        filtered_outer = (
            "filter:contrast(var(--classification2D-contrast)) "
            'brightness(var(--classification2D-brightness));" class="cls2Dimg'
        )

        for template, raster_count in ((shared_tile, 1), (sieve, 2)):
            self.assertEqual(template.count("cls2Draster absolute inset-0"), raster_count)
            self.assertEqual(
                template.count("filter:contrast(var(--classification2D-contrast))"),
                raster_count,
            )
            self.assertNotIn(filtered_outer, template)

        self.assertIn("mskcanvas absolute inset-0 z-1", shared_tile)
        self.assertIn("clscheck absolute z-2", shared_tile)
        self.assertEqual(sieve.count("xmark hidden absolute inset-0 z-2"), 2)

    def test_2d_class_context_menus_stack_above_overlays(self):
        shared_controls = self._read_template(
            "includes/_cls2D_selection_controls.html"
        )
        sieve = self._read_template("nice_stream/zoomsieveparticles.html")
        menu_layer = 'name="selectmenu" class="hidden fixed z-20'

        self.assertIn(menu_layer, shared_controls)
        self.assertEqual(sieve.count(menu_layer), 2)

    def test_zoom_log_template_uses_dataset_not_workspace_property(self):
        content = self._read_template("nice_stream/includes/_zoom_log_errors_parts_body.html")
        self.assertNotIn("panel.workspace", content)
        self.assertIn("panel.dataset.expanded", content)

    def test_workspace_reload_guard_skips_when_job_builder_visible(self):
        content = self._read_template("workspace.html")
        self.assertIn("isJobBuilderVisible", content)
        self.assertIn("&& !isJobBuilderVisible()", content)

    def test_workspace_flow_uses_vendored_vertical_interactive_graph(self):
        flow = self._read_template("jobs_flow.html")
        base_dir = Path(__file__).resolve().parents[1]
        flow_script = (
            base_dir / "static" / "nice_lite" / "workspace_flow.js"
        ).read_text(encoding="utf-8")

        self.assertIn("flow_graph|json_script", flow)
        self.assertIn("vendor/cytoscape/3.34.3/cytoscape.min.js", flow)
        self.assertIn(
            "vendor/cytoscape-dagre/4.0.1/cytoscape-dagre.min.js",
            flow,
        )
        self.assertIn("nice_lite/job_card_actions.js", flow)
        self.assertIn("nice_lite/workspace_flow.js", flow)
        self.assertIn('id="workspace_flow_graph"', flow)
        self.assertIn("{% include 'includes/_job_flow_card.html' %}", flow)
        flow_card = self._read_template("includes/_job_flow_card.html")
        self.assertIn("{% include 'includes/_panel_header.html'", flow_card)
        self.assertIn("{% include 'includes/_job_card_footer.html'", flow_card)
        self.assertIn("openJobView(this.querySelector('form.viewform'))", flow_card)
        self.assertNotIn("read_only", flow_card)
        self.assertEqual(flow_card.count("show_description_editor=True"), 2)
        self.assertEqual(flow_card.count("compact=True"), 2)
        self.assertIn('name: "dagre"', flow_script)
        self.assertIn('rankDir: "TB"', flow_script)
        self.assertIn('card.dataset.flowNodeId', flow_script)
        self.assertIn("cy.fit", flow_script)

    def test_job_builder_button_closes_visible_builder_and_opens_hidden_builder(self):
        workspace = self._read_template("workspace.html")

        self.assertIn('onsubmit="return toggleJobBuilder(event)"', workspace)
        self.assertIn('title="toggle job builder" aria-label="toggle job builder"', workspace)
        self.assertIn("const toggleJobBuilder = (event) => {", workspace)
        self.assertIn("if (!isJobBuilderVisible()) return true;", workspace)
        self.assertIn("event.preventDefault();", workspace)
        self.assertIn("closeWorkspaceJobBuilder();", workspace)
        self.assertIn('iframe.setAttribute("src", "");', workspace)
        self.assertIn('iframe.setAttribute("hidden", "hidden");', workspace)
        self.assertIn('iframe.classList.add("hidden");', workspace)

    def test_workspace_refresh_button_posts_missing_directory_cleanup(self):
        content = self._read_template("workspace.html")

        self.assertIn('<form method="POST" action="{% url \'nice_lite:refresh_workspace_jobs\' %}">', content)
        self.assertIn('title="refresh job cards"', content)
        self.assertIn("{% csrf_token %}", content)

    def test_workspace_has_job_style_title_bar_with_parent_project_back_link(self):
        workspace = self._read_template("workspace.html")
        nav_header = self._read_template("includes/_nav_header.html")

        self.assertIn(
            "{% include 'includes/_nav_header.html' with ",
            workspace,
        )
        self.assertIn("header_type='workspace'", workspace)
        self.assertIn("back_project_id=current_project_id", workspace)
        self.assertIn("back_target='_parent'", workspace)
        self.assertIn("back_aria_label='back to project'", workspace)
        self.assertIn("workspace_title=current_workspace_name", workspace)
        self.assertNotIn('<header class="bg-streambar', workspace)
        self.assertNotIn('viewBox="0 0 12 12"', workspace)
        self.assertIn("bg-streambar border-b border-streamline px-4 h-10", nav_header)
        self.assertIn("?selected_project_id={{ back_project_id }}", nav_header)
        self.assertIn('target="{{ back_target }}"', nav_header)
        self.assertIn("{{ workspace_title }}</span>", nav_header)

        rendered_header = render_to_string(
            "includes/_nav_header.html",
            {
                "header_type": "workspace",
                "workspace_title": "workspace 2",
                "back_url": "/",
                "back_project_id": 7,
                "back_target": "_parent",
                "back_aria_label": "back to project",
            },
        )
        self.assertIn('href="/?selected_project_id=7"', rendered_header)
        self.assertIn('target="_parent"', rendered_header)
        self.assertIn('aria-label="back to project"', rendered_header)
        self.assertIn(">workspace 2</span>", rendered_header)

    def test_browser_messages_remain_visible(self):
        content = self._read_template("messages.html")
        index = self._read_template("index.html")
        project = self._read_template("project.html")
        workspace = self._read_template("workspace.html")
        stream = self._read_template("nice_stream/streamview.html")
        batch = self._read_template("nice_batch/batchview.html")
        manual_picker = self._read_template("nice_batch/manual_picker.html")
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertIn('id="message_alert"', content)
        self.assertIn("w-full flex-shrink-0", content)
        self.assertNotIn("absolute", content)
        self.assertNotIn("setTimeout", content)
        self.assertNotIn('style.display="none"', content)
        message_include = "{% include 'messages.html' %}"
        for template, footer_marker in (
            (project, "<footer class="),
            (workspace, "<!-- Workspace details footer"),
            (stream, "{% include 'includes/_job_details.html' %}"),
            (batch, "{% include 'includes/_job_details.html' %}"),
            (manual_picker, "{% include 'includes/_job_details.html' %}"),
        ):
            self.assertLess(template.index(message_include), template.index(footer_marker))

        self.assertIn("{% if not project or current_workspace_id %}", index)
        self.assertIn("data-nice-message-footer", jobbuilder)
        # the footers the message bar is moved above, as rendered (not the script that names them)
        rendered_footers = [
            element for element in _parsed_tags(render_to_string("jobbuilder.html", {}))
            if "data-nice-message-footer" in element.attrs
        ]
        self.assertEqual(len(rendered_footers), 3)
        self.assertIn("{% include 'messages.html' %}", jobbuilder)
        self.assertIn("function positionBuilderMessages()", jobbuilder)
        self.assertEqual(jobbuilder.count("positionBuilderMessages();"), 2)
        self.assertNotIn("MutationObserver", content)
        self.assertNotIn("MutationObserver", jobbuilder)

    def test_jobbuilder_submits_to_named_workspace_iframe(self):
        jobbuilder = self._read_template("jobbuilder.html")
        index = self._read_template("index.html")
        self.assertIn('target="workspace_iframe"', jobbuilder)
        self.assertIn('name="workspace_iframe"', index)

    def test_project_selector_restores_its_most_recent_workspace(self):
        index = self._read_template("index.html")

        self.assertIn('onchange="selectProjectWorkspace(this)"', index)
        self.assertIn('data-recent-workspace-input', index)
        self.assertIn('const workspaceStorageKey = (projectId) => `${WORKSPACE_KEY}:${projectId}`;', index)
        self.assertIn('const workspaceId = rememberedWorkspace(select.value);', index)
        self.assertIn('workspaceInput.value = workspaceId || "";', index)
        self.assertIn(
            "const wantsWorkspaceId = !params.has(PROJECT_KEY) && !params.has(WORKSPACE_KEY)",
            index,
        )
        self.assertIn(
            'sessionStorage.setItem(workspaceStorageKey(currentProjectId), currentWorkspaceId);',
            index,
        )

    def test_project_page_reuses_nav_header_with_previous_project_back_control(self):
        project = self._read_template("project.html")
        nav_header = self._read_template("includes/_nav_header.html")
        index = self._read_template("index.html")

        self.assertIn(
            "{% include 'includes/_nav_header.html' with "
            "header_type='project' project_title=project.name %}",
            project,
        )
        self.assertIn('data-project-back disabled aria-disabled="true"', nav_header)
        self.assertIn('title="no previous project"', nav_header)
        self.assertIn('{% if header_type == "project" %}', nav_header)
        self.assertIn("{{ project_title }}</span>", nav_header)
        self.assertIn('const PREVIOUS_PROJECT_KEY = "previous_project_id";', index)
        self.assertIn("sessionStorage.setItem(PREVIOUS_PROJECT_KEY, storedProjectId);", index)
        self.assertIn('document.querySelector("[data-project-back]")', index)
        self.assertIn("projectBackButton.disabled = false;", index)
        self.assertIn("previousProjectId !== currentProjectId", index)

        rendered_header = render_to_string(
            "includes/_nav_header.html",
            {
                "header_type": "project",
                "project_title": "project 2",
            },
        )
        self.assertIn("data-project-back", rendered_header)
        self.assertIn(" disabled", rendered_header)
        self.assertIn('aria-disabled="true"', rendered_header)
        self.assertIn(">project 2</span>", rendered_header)

    def test_projects_page_uses_project_details_and_workspace_cards(self):
        projects = self._read_template("project.html")

        self.assertIn("Project details", projects)
        self.assertIn("{% for workspace in workspaces %}", projects)
        self.assertIn("{{ project.name }}", projects)
        self.assertIn("selected_project_id={{ project.id }}", projects)
        self.assertIn("{% url 'nice_lite:create_workspace' %}", projects)
        self.assertIn("border-streamring/20 hover:border-streamring", projects)
        self.assertIn("w-[260px] h-[361px]", projects)
        self.assertIn("border-b border-streamdivider", projects)
        self.assertIn("border-t border-streamdivider", projects)
        self.assertIn("workspace folder", projects)
        self.assertIn("bg-streamaction/10 text-streamaction", projects)
        self.assertIn("bg-streamring/10 text-streamaccent", projects)
        self.assertIn("{% if workspace.has_running_job %}", projects)
        self.assertIn(
            "{% elif workspace.has_jobs and not workspace.has_non_finished_job %}",
            projects,
        )
        self.assertNotIn("{% else %}open{% endif %}", projects)
        self.assertIn("includes/_nav_header.html", projects)
        self.assertNotIn('<header class="bg-streambar', projects)
        self.assertNotIn("<!DOCTYPE html>", projects)
        self.assertNotIn("<body", projects)
        self.assertNotIn('aria-label="project and workspace navigation"', projects)
        self.assertNotIn("workspace_jobs", projects)
        self.assertNotIn("job_builder_iframe", projects)

        index = self._read_template("index.html")
        self.assertIn("{% include 'project.html' %}", index)

    def test_file_browser_openers_forward_current_input_path(self):
        jobbuilder = self._read_template("jobbuilder.html")
        newproject = self._read_template("newproject.html")
        self.assertIn('params.set("selectedpath", selectedPath)', jobbuilder)
        self.assertIn('jobsIframe.setAttribute("src", browserUrl + "?" + params.toString())', jobbuilder)
        self.assertIn('onclick="openProjectDirectoryBrowser(this)"', newproject)
        self.assertIn('params.set("selectedpath", selectedPath)', newproject)

    def test_jobbuilder_converts_dropped_file_uris_to_paths(self):
        jobbuilder = self._read_template("jobbuilder.html")

        context = {
            "stream_user_inputs": [
                {"key": "movies", "keytype": "dir", "label": "movies"},
                {"key": "gain", "keytype": "file", "label": "gain"},
                {"key": "threads", "keytype": "int", "label": "threads"},
            ],
            "simple_programs": [{"prg": "demo", "disp": "Demo", "desc": ""}],
            "simple_program_inputs": [{
                "prg": "demo",
                "disp": "Demo",
                "sections": [{
                    "name": "inputs",
                    "inputs": [
                        {"key": "directory", "keytype": "dir", "label": "directory"},
                        {"key": "document", "keytype": "file", "label": "document"},
                        {"key": "count", "keytype": "int", "label": "count"},
                    ],
                }],
            }],
            "single_programs": [{"prg": "demo", "disp": "Demo", "desc": ""}],
            "single_program_inputs": [{
                "prg": "demo",
                "disp": "Demo",
                "sections": [{
                    "name": "inputs",
                    "inputs": [
                        {"key": "directory", "keytype": "dir", "label": "directory"},
                        {"key": "document", "keytype": "file", "label": "document"},
                        {"key": "count", "keytype": "int", "label": "count"},
                    ],
                }],
            }],
            "default_batch_project_file": "/workspace/workspace.simple",
        }
        rendered = render_to_string("jobbuilder.html", context)

        self.assertEqual(jobbuilder.count(" data-path-input"), 8)
        for input_id in (
            "field_movies",
            "field_gain",
            "simple_batch_project_file",
            "batch_demo_directory",
            "batch_demo_document",
            "single_batch_project_file",
            "single_demo_directory",
            "single_demo_document",
        ):
            self.assertRegex(rendered, rf'<input id="{input_id}"[^>]*data-path-input')
        for input_id in ("field_threads", "batch_demo_count", "single_demo_count"):
            self.assertNotRegex(rendered, rf'<input id="{input_id}"[^>]*data-path-input')
        self.assertIn('dataTransfer.getData("text/uri-list")', jobbuilder)
        self.assertIn('dataTransfer.getData("text/plain")', jobbuilder)
        self.assertIn('dataTransfer.getData("text/x-moz-url-data")', jobbuilder)
        self.assertIn('decodeURIComponent(fileUrl.pathname)', jobbuilder)
        self.assertIn('document.addEventListener("drop"', jobbuilder)
        self.assertIn('input.matches("[data-path-input]")', jobbuilder)
        self.assertIn('function applyDroppedFilePath(input, path)', jobbuilder)
        self.assertIn('window.setTimeout(function()', jobbuilder)
        self.assertIn('const insertedPath = fileUriToPath(input.value);', jobbuilder)
        self.assertIn('input.dispatchEvent(new Event("input", {bubbles: true}));', jobbuilder)
        self.assertEqual(jobbuilder.count(" data-batch-project-drop-target"), 2)
        self.assertIn('const BATCH_PROJECT_DRAG_TYPE = "application/x-nice-batch-project";', jobbuilder)
        self.assertIn('input.matches("[data-batch-project-drop-target]")', jobbuilder)
        self.assertIn('event.dataTransfer.getData(BATCH_PROJECT_DRAG_TYPE)', jobbuilder)
        self.assertIn('applyDroppedFilePath(input, batchProjectPath);', jobbuilder)

    def test_new_project_back_button_closes_form_in_parent_shell(self):
        newproject = self._read_template("newproject.html")

        self.assertIn("{% url 'nice_lite:close_new_project' %}", newproject)
        self.assertIn('target="_parent" title="back"', newproject)
        self.assertNotIn("href={% url 'nice_lite:workspace' %}", newproject)

    def test_file_browser_navigation_passes_paths_as_query_parameters(self):
        filebrowser = self._read_template("filebrowser.html")

        self.assertNotIn("{% url 'nice_lite:file_browser' type parentdir %}", filebrowser)
        self.assertNotIn("{% url 'nice_lite:file_browser' type path|add:'/'|add:dir %}", filebrowser)
        self.assertIn('name="selectedpath" value="{{ parentdir }}"', filebrowser)

    def test_batch_file_browser_restore_does_not_show_loading_overlay(self):
        filebrowser = self._read_template("filebrowser.html")

        self.assertIn("const restoreJobsIframe = (iframe) => {", filebrowser)
        self.assertIn('restoreUrl.searchParams.set("force", "1");', filebrowser)
        self.assertNotIn("parent.toggleJobsIframeLoading(true);", filebrowser)

    def test_file_browser_openers_share_last_directory(self):
        filebrowser = self._read_template("filebrowser.html")
        jobbuilder = self._read_template("jobbuilder.html")
        newproject = self._read_template("newproject.html")

        self.assertIn('localStorage.setItem(FILE_BROWSER_LAST_DIRECTORY_KEY, directoryToRemember)', filebrowser)
        for opener in (jobbuilder, newproject):
            self.assertIn('localStorage.getItem("niceFileBrowserLastDirectory")', opener)
            self.assertIn('params.set("remembered", "1")', opener)

    def test_batch_program_selectors_have_search_filters(self):
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertIn('id="simple_program_search"', jobbuilder)
        self.assertIn('placeholder="search simple programs"', jobbuilder)
        self.assertIn('oninput="filterSimplePrograms(this.value)"', jobbuilder)
        self.assertIn('data-simple-program-search=', jobbuilder)
        self.assertIn('id="simple_program_no_results"', jobbuilder)
        self.assertIn('function filterSimplePrograms(query)', jobbuilder)

        self.assertNotIn("select a single program", jobbuilder)
        self.assertIn('id="single_program_search"', jobbuilder)
        self.assertIn('placeholder="search single programs"', jobbuilder)
        self.assertIn('oninput="filterSinglePrograms(this.value)"', jobbuilder)
        self.assertIn('data-single-program-search=', jobbuilder)
        self.assertIn('id="single_program_no_results"', jobbuilder)
        self.assertIn('function filterSinglePrograms(query)', jobbuilder)

        self.assertGreaterEqual(jobbuilder.count('absolute right-2'), 2)
        self.assertIn('program.classList.toggle("hidden", !matches)', jobbuilder)

    def test_batch_developer_mode_uses_commander_and_argument_names(self):
        jobbuilder = self._read_template("jobbuilder.html")
        context = {
            "stream_user_inputs": [{
                "key": "nthr",
                "keytype": "int",
                "label": "Stream thread count",
            }],
            "simple_programs": [{"prg": "simple_demo", "disp": "Friendly SIMPLE", "desc": ""}],
            "simple_program_inputs": [{
                "prg": "simple_demo",
                "disp": "Friendly SIMPLE",
                "sections": [{
                    "name": "compute",
                    "inputs": [{
                        "key": "nthr",
                        "keytype": "int",
                        "label": "Number of threads",
                    }],
                }],
            }],
            "single_programs": [{"prg": "single_demo", "disp": "Friendly SINGLE", "desc": ""}],
            "single_program_inputs": [{
                "prg": "single_demo",
                "disp": "Friendly SINGLE",
                "sections": [{
                    "name": "input_output",
                    "inputs": [{
                        "key": "mskdiam",
                        "keytype": "float",
                        "label": "Mask diameter",
                    }],
                }],
            }],
            "default_batch_project_file": "/workspace/workspace.simple",
        }
        rendered = render_to_string("jobbuilder.html", context)

        self.assertEqual(jobbuilder.count('id="batch_visibility_control"'), 1)
        self.assertLess(
            jobbuilder.index('id="batch_visibility_control"'),
            jobbuilder.index('id="tab_stream"'),
        )
        self.assertIn(
            'data-batch-commander-label data-friendly-name="Friendly SIMPLE" '
            'data-commander-name="simple_demo">Friendly SIMPLE</span>',
            rendered,
        )
        self.assertIn(
            'data-batch-commander-label data-friendly-name="Friendly SINGLE" '
            'data-commander-name="single_demo">Friendly SINGLE</span>',
            rendered,
        )
        self.assertEqual(
            rendered.count('<span class="block text-xs font-medium text-streamtext" data-batch-commander-label'),
            2,
        )
        self.assertIn('for="field_nthr">Stream thread count</label>', rendered)
        self.assertIn(
            'data-friendly-label="Number of threads" data-argument-key="nthr">Number of threads</span>',
            rendered,
        )
        self.assertIn(
            'data-friendly-label="Mask diameter" data-argument-key="mskdiam">Mask diameter</span>',
            rendered,
        )
        self.assertEqual(rendered.count('>input project</label>'), 2)
        self.assertEqual(rendered.count("<span data-batch-argument-label"), 2)
        self.assertIn('const showDeveloperNames = mode === "developer";', jobbuilder)
        self.assertIn('document.querySelectorAll("[data-batch-commander-label]")', jobbuilder)
        self.assertIn('? label.dataset.commanderName', jobbuilder)
        self.assertIn(': label.dataset.friendlyName;', jobbuilder)
        self.assertIn('? label.dataset.argumentKey', jobbuilder)
        self.assertIn(': label.dataset.friendlyLabel;', jobbuilder)
        self.assertIn('updateSelectedProgramTitle("simple", selectedSimpleProgramKey);', jobbuilder)
        self.assertIn('updateSelectedProgramTitle("single", selectedSingleProgramKey);', jobbuilder)

    def test_batch_tabs_restore_selected_commanders(self):
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertIn("showSimpleProgramConfig(selectedSimpleProgramKey);", jobbuilder)
        self.assertIn("selectedSimpleProgramKey = programKey;", jobbuilder)
        self.assertIn("selectedSimpleProgramKey = null;", jobbuilder)
        self.assertIn("showSingleProgramConfig(selectedSingleProgramKey);", jobbuilder)
        self.assertIn("selectedSingleProgramKey = programKey;", jobbuilder)
        self.assertIn("selectedSingleProgramKey = null;", jobbuilder)

    def test_batch_start_submits_selected_registered_program_form(self):
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertEqual(jobbuilder.count("action=\"{% url 'nice_lite:create_batch' %}\""), 2)
        self.assertIn('data-batch-package="simple"', jobbuilder)
        self.assertIn('data-batch-package="single"', jobbuilder)
        self.assertIn('name="package" value="simple"', jobbuilder)
        self.assertIn('name="package" value="single"', jobbuilder)
        self.assertIn('name="program" value="{{ program.prg }}"', jobbuilder)
        self.assertIn('onclick="submitSelectedBatch(\'simple\')"', jobbuilder)
        self.assertIn('onclick="submitSelectedBatch(\'single\')"', jobbuilder)
        self.assertIn('function submitSelectedBatch(packageName)', jobbuilder)
        self.assertIn('if (!form) return;', jobbuilder)
        self.assertIn('projectFile.toLowerCase().endsWith(".simple")', jobbuilder)
        self.assertIn('projectFileInput.value = projectFile;', jobbuilder)
        self.assertIn('form.requestSubmit();', jobbuilder)
        self.assertIn('function validateSelectedBatchForm(packageName, programKey, form)', jobbuilder)
        self.assertIn('form.reportValidity();', jobbuilder)
        self.assertIn('complete required fields:', jobbuilder)
        self.assertIn('data-batch-requirement', jobbuilder)
        self.assertIn('requirement.dataset.requirementKeys', jobbuilder)
        self.assertIn('programKey === "import_movies"', jobbuilder)
        self.assertIn('choose a movie-file list or an input movies directory', jobbuilder)
        self.assertIn('id="simple_batch_feedback" role="alert"', jobbuilder)
        self.assertIn('id="single_batch_feedback" role="alert"', jobbuilder)
        self.assertEqual(jobbuilder.count('class="text-streamerror" aria-hidden="true"> *</span>'), 4)
        self.assertIn('const batchSubmissionPending = {simple: false, single: false};', jobbuilder)
        self.assertIn('form.addEventListener("submit", markBatchSubmissionPending);', jobbuilder)
        self.assertIn('button.textContent = "starting...";', jobbuilder)

    def test_batch_project_validation_uses_visible_selection(self):
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertIn('data-requires-project="{{ program.requires_project|yesno:', jobbuilder)
        self.assertIn('form.dataset.requiresProject === "true"', jobbuilder)
        self.assertIn('if (key === "projfile") return Boolean(projectFile);', jobbuilder)

    def test_batch_submission_guard_does_not_change_stream_submission(self):
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertIn("action=\"{% url 'nice_lite:create_stream' %}\"", jobbuilder)
        self.assertIn('<button type="submit"', jobbuilder)
        self.assertEqual(jobbuilder.count('data-batch-package='), 2)
        self.assertIn('document.querySelectorAll("form[data-batch-package]")', jobbuilder)

    def test_stream_force_box_warns_below_default_extract_box(self):
        jobbuilder = self._read_template("jobbuilder.html")

        rendered = render_to_string("jobbuilder.html", {
            "stream_user_inputs": [
                {
                    "key": "box_extract",
                    "keytype": "int",
                    "label": "Force box size (px, optional)",
                    "required": False,
                    "visibility": "standard",
                },
                {
                    "key": "threads",
                    "keytype": "int",
                    "label": "Threads",
                    "required": False,
                    "visibility": "standard",
                },
            ],
            "simple_programs": [],
            "simple_program_inputs": [],
            "single_programs": [],
            "single_program_inputs": [],
            "default_batch_project_file": "",
        })

        self.assertRegex(
            rendered,
            r'<input id="field_box_extract"[^>]*type="number" min="128" step="1"',
        )
        self.assertRegex(
            rendered,
            r'<input id="field_threads"[^>]*type="number" min="0" step="1"',
        )
        self.assertNotIn("warnForSmallForceBox", jobbuilder)

    def test_batch_project_file_selector_starts_empty_without_prefill(self):
        rendered = render_to_string("jobbuilder.html", {
            "stream_user_inputs": [],
            "simple_programs": [{"prg": "demo", "disp": "Demo", "desc": ""}],
            "simple_program_inputs": [{"prg": "demo", "disp": "Demo", "sections": []}],
            "single_programs": [{"prg": "demo", "disp": "Demo", "desc": ""}],
            "single_program_inputs": [{"prg": "demo", "disp": "Demo", "sections": []}],
            "default_batch_project_file": "",
        })

        self.assertIn('id="simple_batch_project_file"', rendered)
        self.assertIn('id="single_batch_project_file"', rendered)
        self.assertNotIn('id="simple_batch_source"', rendered)
        self.assertNotIn('id="single_batch_source"', rendered)
        self.assertEqual(
            rendered.count('name="batch_project_file" value=""'),
            2,
        )
        self.assertEqual(rendered.count('data-required-extension=".simple"'), 2)
        self.assertEqual(
            rendered.count("openWorkspaceBrowser('file', 'simple_batch_project_file', '.simple', 'project_file')"),
            1,
        )
        self.assertEqual(
            rendered.count("openWorkspaceBrowser('file', 'single_batch_project_file', '.simple', 'project_file')"),
            1,
        )

    def test_file_browser_preserves_and_enforces_extension_filter(self):
        filebrowser = self._read_template("filebrowser.html")

        self.assertGreaterEqual(
            filebrowser.count('name="extension" value="{{ required_extension }}"'),
            3,
        )
        self.assertIn('const requiredExtension = "{{ required_extension|escapejs }}";', filebrowser)
        self.assertIn('!selectedpath.value.toLowerCase().endsWith(requiredExtension)', filebrowser)

    def test_batch_inputs_render_current_ui_json_schema(self):
        context = {
            "stream_user_inputs": [],
            "simple_programs": [{"prg": "demo", "disp": "Demo", "desc": ""}],
            "simple_program_inputs": [{
                "prg": "demo",
                "disp": "Demo",
                "sections": [{
                    "name": "inputs",
                    "inputs": [
                        {"key": "mode", "keytype": "multi", "label": "mode", "options": ["one", "two"], "has_default": True, "default": "two"},
                        {"key": "shape", "keytype": "multi", "label": "shape", "options": ["one", "two"], "has_default": True, "default": "two", "value": "one"},
                        {"key": "count", "keytype": "int", "label": "count", "has_default": True, "default": 4},
                        {"key": "offset", "keytype": "num", "label": "offset", "has_default": True, "default": -1.5},
                    ],
                }],
            }],
            "single_programs": [],
            "single_program_inputs": [],
        }

        rendered = render_to_string("jobbuilder.html", context)
        elements = _parsed_tags(rendered)

        def options_of(select_id):
            selects = [element for element in elements if element.tag == "select" and element.attrs.get("id") == select_id]
            self.assertEqual(len(selects), 1, select_id)
            options = [child for child in selects[0].children if child.tag == "option"]
            values = [option.attrs.get("value") for option in options]
            selected = [option.attrs.get("value") for option in options if "selected" in option.attrs]
            return values, selected

        self.assertIn('<form id="batch_form_simple_demo"', rendered)
        # dropdowns (66b10aef5): a blank first option; no saved value selects nothing, not even
        # the default; a saved value selects exactly that option
        self.assertEqual(options_of("batch_demo_mode"), (["", "one", "two"], []))
        self.assertEqual(options_of("batch_demo_shape"), (["", "one", "two"], ["one"]))
        self.assertIn('placeholder="4"', rendered)
        self.assertIn('name="offset" type="number" step="any"', rendered)
        self.assertIn('placeholder="-1.5"', rendered)

    def test_batch_visibility_hides_sections_without_visible_fields(self):
        context = {
            "stream_user_inputs": [],
            "simple_programs": [{"prg": "demo", "disp": "Demo", "desc": ""}],
            "simple_program_inputs": [{
                "prg": "demo",
                "disp": "Demo",
                "sections": [
                    {
                        "name": "standard",
                        "inputs": [{"key": "visible", "keytype": "str", "label": "visible"}],
                    },
                    {
                        "name": "advanced",
                        "inputs": [{
                            "key": "hidden_in_standard",
                            "keytype": "str",
                            "label": "hidden in standard",
                            "visibility": "advanced",
                        }],
                    },
                ],
            }],
            "single_programs": [],
            "single_program_inputs": [],
        }

        rendered = render_to_string("jobbuilder.html", context)
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertEqual(
            len([element for element in _parsed_tags(rendered) if "data-batch-section" in element.attrs]),
            2,
        )
        self.assertIn('data-batch-field-visibility="advanced"', rendered)
        self.assertIn('document.querySelectorAll("[data-batch-section]")', jobbuilder)
        self.assertIn('section.querySelectorAll("[data-batch-field-visibility]")', jobbuilder)
        self.assertIn('section.classList.toggle("hidden", !hasVisibleField);', jobbuilder)

    def test_batch_required_argument_labels_are_bold(self):
        context = {
            "stream_user_inputs": [],
            "simple_programs": [{"prg": "simple_demo", "disp": "Simple Demo", "desc": ""}],
            "simple_program_inputs": [{
                "prg": "simple_demo",
                "disp": "Simple Demo",
                "sections": [{
                    "name": "inputs",
                    "inputs": [
                        {"key": "required_arg", "keytype": "str", "label": "required simple", "required": True},
                        {"key": "optional_arg", "keytype": "str", "label": "optional simple", "required": False},
                    ],
                }],
            }],
            "single_programs": [{"prg": "single_demo", "disp": "Single Demo", "desc": ""}],
            "single_program_inputs": [{
                "prg": "single_demo",
                "disp": "Single Demo",
                "sections": [{
                    "name": "inputs",
                    "inputs": [
                        {"key": "required_arg", "keytype": "str", "label": "required single", "required": True},
                        {"key": "optional_arg", "keytype": "str", "label": "optional single", "required": False},
                    ],
                }],
            }],
            "batch_project_sources": [],
            "default_batch_source": "workspace",
        }

        rendered = render_to_string("jobbuilder.html", context)

        self.assertEqual(
            rendered.count('class="text-xs font-bold text-streamtext whitespace-nowrap"'),
            4,
        )
        elements = _parsed_tags(rendered)
        labels_found = 0
        for field_id, key, label_text, required in (
            ("batch_simple_demo_required_arg", "required_arg", "required simple", True),
            ("batch_simple_demo_optional_arg", "optional_arg", "optional simple", False),
            ("single_single_demo_required_arg", "required_arg", "required single", True),
            ("single_single_demo_optional_arg", "optional_arg", "optional single", False),
        ):
            with self.subTest(field=field_id):
                labels = [element for element in elements if element.tag == "label" and element.attrs.get("for") == field_id]
                self.assertGreaterEqual(len(labels), 1)
                labels_found += len(labels)
                for label in labels:
                    classes = (label.attrs.get("class") or "").split()
                    self.assertIn("font-bold" if required else "font-medium", classes)
                    self.assertNotIn("font-medium" if required else "font-bold", classes)
                    spans = [
                        child for child in label.children
                        if child.tag == "span" and child.attrs.get("data-friendly-label") == label_text
                    ]
                    self.assertEqual(len(spans), 1)
                    self.assertIn("data-batch-argument-label", spans[0].attrs)
                    self.assertEqual(spans[0].attrs.get("data-argument-key"), key)
                    self.assertEqual(spans[0].text, label_text)
        self.assertEqual(labels_found, 4)

    def test_batch_input_requirements_are_rendered_for_client_validation(self):
        context = {
            "stream_user_inputs": [],
            "simple_programs": [{"prg": "new_project", "disp": "New project", "desc": ""}],
            "simple_program_inputs": [{
                "prg": "new_project",
                "disp": "New project",
                "requirements": [{
                    "label": "Project location",
                    "help": "Supply a project name, a project directory, or both.",
                    "min_selected": 1,
                    "max_selected": 2,
                    "keys": ["projname", "dir"],
                }],
                "sections": [],
            }],
            "single_programs": [],
            "single_program_inputs": [],
            "batch_project_sources": [],
            "default_batch_source": "workspace",
        }

        rendered = render_to_string("jobbuilder.html", context)

        self.assertIn("data-batch-requirement", rendered)
        self.assertIn('data-requirement-keys="projname,dir"', rendered)
        self.assertIn("Supply a project name, a project directory, or both.", rendered)

    def test_batch_panels_match_stream_spacing(self):
        jobbuilder = self._read_template("jobbuilder.html")

        heading_classes = "text-xs font-semibold text-streamtext text-left mb-6 mx-4 uppercase tracking-widest"
        footer_classes = "flex items-center justify-end mt-3 p-2 border-t border-streamline gap-2"
        button_classes = "text-xs px-6 py-1.5 rounded-lg font-medium bg-streamaccent text-white hover:bg-streamring transition-colors"
        self.assertEqual(jobbuilder.count(heading_classes), 3)
        self.assertEqual(jobbuilder.count(footer_classes), 3)
        self.assertEqual(jobbuilder.count(button_classes), 6)
        self.assertIn('id="simple_config_panel" class="hidden flex flex-1 flex-col mx-4 pb-16"', jobbuilder)
        self.assertIn('id="single_config_panel" class="hidden flex flex-1 flex-col mx-4 pb-16"', jobbuilder)
        self.assertIn('id="simple_batch_start" type="button"', jobbuilder)
        self.assertIn('id="single_batch_start" type="button"', jobbuilder)
        self.assertEqual(jobbuilder.count('onclick="closeJobBuilder()"'), 3)

    def test_batch_cards_reuse_stream_stop_and_delete_controls(self):
        batch_card = self._read_template("nice_batch/includes/_batch_card.html")
        batch_footer = self._read_template("includes/_job_card_footer.html")
        jobs = self._read_template("jobs_cards.html")
        jobs_table = self._read_template("jobs_table.html")
        base_dir = Path(__file__).resolve().parents[1]
        actions = (
            base_dir / "static" / "nice_lite" / "job_card_actions.js"
        ).read_text(encoding="utf-8")

        self.assertIn(
            "{% include 'includes/_job_card_footer.html' with card_type='batch' %}",
            batch_card,
        )
        self.assertIn("{% url 'nice_lite:stop_batch' %}", batch_footer)
        self.assertIn('onclick="stopBatchJob(this)"', batch_footer)
        self.assertIn('<circle cx="8" cy="8" r="6"/>', batch_footer)
        self.assertIn('<rect x="5.5" y="5.5" width="5" height="5"', batch_footer)
        self.assertIn("{% url 'nice_lite:delete_batch' %}", batch_footer)
        self.assertIn('onclick="deleteBatchJob(this)"', batch_footer)
        self.assertIn('<polyline points="2,4 14,4"/>', batch_footer)
        self.assertIn(
            '<path d="M5 4V3a1 1 0 0 1 1-1h4a1 1 0 0 1 1 1v1M6 7v5M10 7v5M3 4l1 9a1 1 0 0 0 1 1h6a1 1 0 0 0 1-1l1-9"/>',
            batch_footer,
        )
        self.assertIn("nice_lite/job_card_actions.js", jobs)
        self.assertIn("nice_lite/job_card_actions.js", jobs_table)
        self.assertIn("window.stopBatchJob = (button) => {", actions)
        self.assertIn("{% url 'nice_lite:finish_batch' %}", batch_footer)
        self.assertIn('onclick="markBatchJobFinished(this)"', batch_footer)
        self.assertIn("window.markBatchJobFinished = (button) => {", actions)
        self.assertIn("{% url 'nice_lite:clone_batch' %}", batch_footer)
        self.assertIn('target="job_builder_iframe"', batch_footer)
        self.assertIn('<button type="submit"', batch_footer)
        self.assertNotIn("window.rerunBatchJob", actions)
        self.assertIn("{% url 'nice_lite:clone_batch' %}", jobs_table)
        self.assertIn('target="job_builder_iframe"', jobs_table)
        self.assertNotIn("const rerunBatchJob = (button) => {", jobs_table)
        self.assertNotIn("const stopBatchJob = (button) => {", jobs_table)
        self.assertNotIn("const deleteStream = (button) => {", jobs_table)
        self.assertIn("window.deleteBatchJob = (button) => {", actions)
        self.assertIn("permanently delete batch job", actions)
        self.assertIn("This cannot be undone.", actions)

    def test_batch_footer_marks_only_queued_or_failed_jobs_finished(self):
        job = {
            "id": 7,
            "pckg": "simple",
            "prog": "import_movies",
            "status": "queued",
        }

        queued = render_to_string(
            "includes/_job_card_footer.html",
            {"job": job, "card_type": "batch"},
        )
        job["status"] = "failed"
        failed = render_to_string(
            "includes/_job_card_footer.html",
            {"job": job, "card_type": "batch"},
        )
        self.assertIn('title="mark batch job finished"', queued)
        self.assertIn('action="/finishbatch"', queued)
        self.assertIn('name="mark_finished" value="1"', queued)
        self.assertIn('title="mark batch job finished"', failed)

        for status in ("running", "finished", "stopped"):
            with self.subTest(status=status):
                job["status"] = status
                rendered = render_to_string(
                    "includes/_job_card_footer.html",
                    {"job": job, "card_type": "batch"},
                )
                self.assertNotIn('title="mark batch job finished"', rendered)

    def test_batch_rerun_form_opens_selected_program_with_saved_values(self):
        rendered = render_to_string("jobbuilder.html", {
            "stream_user_inputs": [],
            "simple_programs": [{
                "prg": "refine2D",
                "disp": "Create 2D Classes",
                "desc": "",
            }],
            "simple_program_inputs": [{
                "prg": "refine2D",
                "disp": "Create 2D Classes",
                "requirements": [],
                "rerun_of": 17,
                "sections": [{
                    "name": "compute",
                    "inputs": [{
                        "key": "nthr",
                        "keytype": "int",
                        "label": "Threads",
                        "value": "8",
                    }],
                }],
            }],
            "single_programs": [],
            "single_program_inputs": [],
            "default_batch_project_file": "/workspace/input.simple",
            "batch_prefill": {
                "job_id": 17,
                "package": "simple",
                "program": "refine2D",
            },
        })

        self.assertIn('name="rerun_of" value="17"', rendered)
        self.assertIn(
            'id="batch_refine2D_nthr" name="nthr" type="number" min="0" step="1"',
            rendered,
        )
        self.assertIn('value="8"', rendered)
        self.assertIn('value="/workspace/input.simple"', rendered)
        self.assertIn('const batchPrefillPackage = "simple";', rendered)
        self.assertIn('const batchPrefillProgram = "refine2D";', rendered)
        self.assertIn('selectBuilderTab("simple_batch");', rendered)

    def test_batch_card_controls_follow_job_status(self):
        job = {
            "id": 7,
            "disp": 1,
            "name": "import movies",
            "dirc": "1_import_movies",
            "args": {},
            "pckg": "simple",
            "prog": "import_movies",
            "master_stats": {},
            "status": "running",
        }

        context = {"job": job}
        running = render_to_string("nice_batch/includes/_batch_card.html", context)
        job["status"] = "queued"
        queued = render_to_string("nice_batch/includes/_batch_card.html", context)
        job["status"] = "finished"
        finished = render_to_string("nice_batch/includes/_batch_card.html", context)

        self.assertIn('title="stop batch job"', running)
        self.assertIn('title="clone batch job"', running)
        self.assertNotIn('title="mark batch job finished"', running)
        self.assertNotIn('title="delete batch job"', running)

        self.assertNotIn('title="stop batch job"', queued)
        self.assertIn('title="mark batch job finished"', queued)
        self.assertIn('title="clone batch job"', queued)
        self.assertIn('title="delete batch job"', queued)

        self.assertNotIn('title="stop batch job"', finished)
        self.assertNotIn('title="mark batch job finished"', finished)
        self.assertIn('title="clone batch job"', finished)
        self.assertIn('title="delete batch job"', finished)

    def test_active_batch_card_submits_to_detail_route(self):
        job = {
            "id": 7,
            "disp": 1,
            "name": "Import Movie Data",
            "dirc": "1_import_movies",
            "args": {},
            "pckg": "simple",
            "prog": "import_movies",
            "master_stats": {},
            "status": "finished",
        }

        rendered = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )

        self.assertIn('action="/viewbatch/7"', rendered)
        self.assertIn('target="_parent"', rendered)
        self.assertIn('class="viewform hidden"', rendered)
        self.assertNotIn("class_selector", rendered)

        job["prog"] = "solve2D"
        class_average_rendered = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )
        self.assertIn('action="/viewbatch/7"', class_average_rendered)
        self.assertNotIn("class_selector", class_average_rendered)

    def test_active_3d_batch_cards_open_volume_output(self):
        job = {
            "id": 7,
            "disp": 9,
            "name": "Initial 3D Reconstruction",
            "dirc": "9_solve3D",
            "args": {},
            "pckg": "simple",
            "prog": "solve3D",
            "master_stats": {},
            "status": "finished",
        }

        rendered = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )

        self.assertIn('action="/viewbatch/7"', rendered)
        self.assertIn('name="volume_viewer" value="1"', rendered)

        job["prog"] = "refine3D_states"
        job["status"] = "running"
        states_rendered = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )
        self.assertIn('name="volume_viewer" value="1"', states_rendered)
        states_table = render_to_string("jobs_table.html", {"jobs": [job]})
        self.assertIn('/viewbatch/7?volume_viewer=1', states_table)

        job["prog"] = "solve2D"
        other_output = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )
        self.assertNotIn('name="volume_viewer"', other_output)

    def test_finished_batch_card_defers_drag_state_until_builder_is_open(self):
        project_path = "/workspace/7_solve2D/workspace.simple"
        job = {
            "id": 7,
            "disp": 7,
            "name": "Create 2D Class Averages",
            "dirc": "7_solve2D",
            "args": {},
            "pckg": "simple",
            "prog": "solve2D",
            "master_stats": {},
            "status": "finished",
            "batch_project_drag_path": project_path,
        }

        rendered = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )
        opening_tag = rendered.split(">", 1)[0]

        self.assertIn("cursor cursor-pointer", opening_tag)
        self.assertNotIn("cursor-grab", opening_tag)
        self.assertNotIn("draggable=", opening_tag)
        self.assertIn(f'data-batch-project-path="{project_path}"', rendered)
        self.assertIn('ondragstart="dragBatchProject(event)"', rendered)

        job["batch_project_drag_path"] = ""
        unavailable = render_to_string(
            "nice_batch/includes/_batch_card.html",
            {"job": job},
        )
        self.assertNotIn('data-batch-project-path=', unavailable)
        self.assertNotIn('ondragstart="dragBatchProject(event)"', unavailable)

    def test_job_card_project_drag_keeps_artifact_payload_separate(self):
        jobs = self._read_template("jobs_cards.html")
        base_dir = Path(__file__).resolve().parents[1]
        actions = (
            base_dir / "static" / "nice_lite" / "job_card_actions.js"
        ).read_text(encoding="utf-8")

        self.assertIn('const dragBatchProject = (event) => {', jobs)
        self.assertIn('source.closest(".artifact-drag-row [draggable=\'true\']")', jobs)
        self.assertIn('event.dataTransfer.setData(BATCH_PROJECT_DRAG_TYPE, projectPath);', jobs)
        self.assertIn('window.dragArtifact = (event, jobIdValue, dataType) => {', actions)
        self.assertIn('event.dataTransfer.setData("application/json", payload);', actions)
        self.assertIn('event.dataTransfer.setData("text/plain", payload);', actions)
        self.assertIn('const isJobBuilderActive = () => {', actions)
        self.assertIn('card.draggable = active;', actions)
        self.assertIn('card.classList.toggle("cursor-pointer", !active);', actions)
        self.assertIn('card.classList.toggle("cursor-grab", active);', actions)

    def test_job_builder_artifact_icons_overlay_only_job_card_footers(self):
        stream_card = self._read_template("nice_stream/includes/_stream_card.html")
        batch_card = self._read_template("nice_batch/includes/_batch_card.html")
        footer = self._read_template("includes/_job_card_footer.html")
        artifact_row = self._read_template("includes/_artifact_drag_row.html")

        self.assertNotIn("artifact-drag-row", stream_card)
        self.assertNotIn("artifact-drag-row", batch_card)
        self.assertEqual(
            footer.count("{% include 'includes/_artifact_drag_row.html' %}"),
            2,
        )
        self.assertIn(
            'class="artifact-drag-row hidden absolute inset-0',
            artifact_row,
        )
        self.assertIn("nice_lite/job_card_actions.js", self._read_template("jobs_flow.html"))
        self.assertEqual(artifact_row.count(" title="), 6)
        self.assertEqual(artifact_row.count(" aria-label="), 6)
        self.assertNotIn("group-hover:", artifact_row)

    def test_scale_volume_and_reproject_stack_icons_carry_owned_output_paths(self):
        scale_output = render_to_string(
            "includes/_artifact_drag_row.html",
            {"job": {
                "id": 7,
                "artifact_drag_paths": {"volume3D": "/workspace/7_scale/outvol.mrc"},
            }},
        )
        reproject_output = render_to_string(
            "includes/_artifact_drag_row.html",
            {"job": {
                "id": 8,
                "artifact_drag_paths": {"particles": "/workspace/8_reproject/reprojs.mrcs"},
            }},
        )

        self.assertIn('data-artifact-path="/workspace/7_scale/outvol.mrc" ondragstart="dragArtifact(event, \'7\', \'volume3D\')"', scale_output)
        self.assertNotIn('data-artifact-path="/workspace/7_scale/outvol.mrc" ondragstart="dragArtifact(event, \'7\', \'particles\')"', scale_output)
        self.assertIn('data-artifact-path="/workspace/8_reproject/reprojs.mrcs" ondragstart="dragArtifact(event, \'8\', \'particles\')"', reproject_output)

    def test_job_builder_accepts_typed_volume_and_particle_stack_drops(self):
        jobbuilder = self._read_template("jobbuilder.html")

        self.assertEqual(jobbuilder.count('data-artifact-drop-type="volume3D"'), 2)
        self.assertEqual(jobbuilder.count('data-artifact-drop-type="particles"'), 2)
        self.assertEqual(
            jobbuilder.count('input.key == "stk" or input.key == "pickrefs"'),
            2,
        )
        self.assertIn('function getDroppedJobArtifact(dataTransfer)', jobbuilder)
        self.assertIn('dataTransfer.getData("application/json")', jobbuilder)
        self.assertIn('dataTransfer.getData("text/plain")', jobbuilder)
        self.assertIn('input.dataset.artifactDropType === artifact.dataType', jobbuilder)
        self.assertIn('applyDroppedFilePath(input, artifact.path);', jobbuilder)

    def test_active_batch_detail_has_opt_in_molstar_volume_viewer(self):
        batch_view = self._read_template("nice_batch/batchview.html")
        cls3d_viewer = self._read_template("includes/_cls3D_viewer.html")
        state_detail = self._read_template("includes/_cls3D_state_detail.html")
        volume_viewer = self._read_template("includes/_cls3D_volume_viewer.html")
        volume_output = {
            "path": "/workspace/9_solve3D/recvol_state01.mrc",
            "cache_version": "123-456",
            "name": "recvol_state01.mrc",
            "stage": "stage1",
            "state": 1,
            "kind": "volpath",
            "width": 256,
            "height": 256,
            "depth": 256,
            "voxel_size": (1.3, 1.3, 1.3),
            "minimum": -2.0,
            "maximum": 8.0,
        }
        stage = {
            "key": "stage1",
            "states": [{"state": 1}],
            "volume_outputs": [volume_output],
            "volume_kinds": [{"key": "volpath", "label": "volume"}],
        }
        context = {
            "jobid": 7,
            "disp": 9,
            "name": "Initial 3D Reconstruction",
            "desc": "",
            "prog": "solve3D",
            "proj": "project",
            "dset": "workspace",
            "args": {},
            "created": "today",
            "folder": "/workspace/9_solve3D",
            "jobstats": {"cls3D": {"stage1": [{"state": 1}]}},
            "cls3d_stages": [stage],
            "log": [],
            "error": None,
            "arguments": [],
            "submitted_argument_count": 0,
            "volume_viewer_requested": True,
            "volume_outputs": [volume_output],
        }

        rendered = render_to_string("nice_batch/batchview.html", context)
        basic_viewer = render_to_string(
            "includes/_3D_viewer.html",
            {"jobid": 7, "volume_outputs": [volume_output]},
        )

        self.assertIn("{% include 'includes/_cls3D_viewer.html'", batch_view)
        self.assertIn(
            "{% include 'includes/_cls3D_state_detail.html'",
            cls3d_viewer,
        )
        self.assertIn(
            "{% include 'includes/_cls3D_volume_viewer.html' %}",
            state_detail,
        )
        self.assertIn("{% include 'includes/_slider.html'", volume_viewer)
        self.assertIn('data-panel-target="volume3D"', rendered)
        self.assertIn("<span>3D volumes</span>", rendered)
        self.assertIn('data-panel="volume3D"', rendered)
        self.assertIn("data-basic-3d-viewer", volume_viewer)
        self.assertIn("data-volume-molstar", rendered)
        self.assertIn("recvol_state01.mrc?v=123-456", rendered)
        self.assertIn("/batchvolume/7/recvol_state01.mrc?v=123-456", basic_viewer)
        self.assertIn("data-volume-isovalue", rendered)
        self.assertIn("data-volume-isovalue-text", rendered)
        self.assertIn("molstar@5.11.0/build/viewer/molstar.css", rendered)
        self.assertIn("molstar@5.11.0/build/viewer/molstar.js", rendered)
        self.assertIn("nice_lite/molstar_volume_viewer.js", rendered)
        self.assertNotIn("molstar_volume_viewer.js?v=", rendered)

        context["volume_viewer_requested"] = False
        context["volume_outputs"] = []
        stage["volume_outputs"] = []
        stage["volume_kinds"] = []
        default_off = render_to_string("nice_batch/batchview.html", context)

        self.assertIn('data-panel-target="volume3D"', default_off)
        self.assertNotIn("data-volume-molstar", default_off)
        self.assertNotIn("molstar@5.11.0", default_off)

    @staticmethod
    def _volume_output(kind, name, state=1):
        return {
            "path": f"/workspace/9_solve3D/{name}",
            "cache_version": "123-456",
            "name": name,
            "stage": "stage1",
            "state": state,
            "kind": kind,
            "width": 64,
            "height": 64,
            "depth": 64,
            "voxel_size": (1.3, 1.3, 1.3),
            "minimum": -2.0,
            "maximum": 8.0,
        }

    @staticmethod
    def _volume_download_items(rendered):
        """Return (attributes, class tokens, text) for each per-volume download menu item."""
        items = []
        for attributes, text in re.findall(
            r"<a\b([^>]*\bdata-volume-download-item\b[^>]*)>(.*?)</a>", rendered, re.S,
        ):
            classes = re.search(r'\bclass="([^"]*)"', attributes).group(1).split()
            items.append((attributes, classes, " ".join(text.split())))
        return items

    def test_volume_viewer_downloads_name_the_original_files(self):
        outputs = [
            self._volume_output("volpath", "recvol_state01.mrc"),
            self._volume_output("lppath", "recvol_state01_lp.mrc"),
        ]
        rendered = render_to_string("includes/_cls3D_volume_viewer.html", {
            "volume_outputs": outputs,
            "volume_kinds": [{"key": "volpath", "label": "raw"}, {"key": "lppath", "label": "lowpass"}],
            "volume_download_label": "stage1",
        })

        # Each option's download names the same file Mol* loads, through the original-file route.
        options = [
            attributes for attributes in re.findall(r"<option\b([^>]*)>", rendered)
            if "data-volume-state" in attributes
        ]
        self.assertEqual(len(options), len(outputs))
        for attributes, output in zip(options, outputs):
            value = re.search(r'\bvalue="([^"]*)"', attributes).group(1)
            download = re.search(r'\bdata-volume-download="([^"]*)"', attributes).group(1)
            self.assertEqual(value.split("?")[0], reverse("nice_lite:volume", args=[output["path"]]))
            self.assertEqual(download, reverse("nice_lite:volume_download", args=[output["path"]]))

        first_download = reverse("nice_lite:volume_download", args=[outputs[0]["path"]])
        self.assertEqual(rendered.count(f'href="{first_download}"'), 2)

        # The menu offers each volume type as its own original file; the displayed one is marked.
        # Its only other entry is the ZIP.
        self.assertEqual(rendered.count('role="menuitem"'), len(outputs) + 1)
        items = self._volume_download_items(rendered)
        self.assertEqual(len(items), len(outputs))
        for (attributes, classes, text), output, label in zip(items, outputs, ("raw", "lowpass")):
            href = re.search(r'\bhref="([^"]*)"', attributes).group(1)
            self.assertEqual(href, reverse("nice_lite:volume_download", args=[output["path"]]))
            self.assertIn(f'data-volume-download-state="{output["state"]}"', attributes)
            self.assertIn(f'data-volume-download-kind="{output["kind"]}"', attributes)
            self.assertIn("download", attributes.split())
            self.assertEqual(text, f"{label} (.mrc)")
            self.assertNotIn("hidden", classes)
            # Every type reads as clickable (not the pale icon grey); the displayed one is tinted.
            self.assertIn("text-streamtext", classes)
            self.assertNotIn("text-streamicon", classes)
        self.assertTrue({"font-medium", "bg-streamring/20"} <= set(items[0][1]))
        self.assertFalse({"font-medium", "bg-streamring/20"} & set(items[1][1]))

        self.assertIn(f'action="{reverse("nice_lite:volume_zip")}"', rendered)
        self.assertIn("all volumes (.zip)", rendered)
        self.assertEqual(rendered.count('name="src"'), len(outputs))
        for output in outputs:
            self.assertIn(f'<input type="hidden" name="src" value="{output["path"]}">', rendered)
        self.assertIn('<input type="hidden" name="label" value="stage1">', rendered)
        self.assertIn("data-volume-download-toggle", rendered)
        self.assertIn("data-volume-download-menu", rendered)
        self.assertIn(
            "volume_download_label=stage.key",
            self._read_template("includes/_cls3D_viewer.html"),
        )

    def test_volume_viewer_menu_lists_the_displayed_states_volume_types(self):
        outputs = [
            self._volume_output("volpath", "recvol_state01.mrc", state=1),
            self._volume_output("lppath", "recvol_state01_lp.mrc", state=1),
            self._volume_output("volpath", "recvol_state02.mrc", state=2),
            self._volume_output("lppath", "recvol_state02_lp.mrc", state=2),
        ]
        rendered = render_to_string("includes/_cls3D_volume_viewer.html", {
            "volume_outputs": outputs,
            "volume_kinds": [{"key": "volpath", "label": "raw"}, {"key": "lppath", "label": "lowpass"}],
        })

        # One item per state and type; only the first (displayed) state's types start visible.
        items = self._volume_download_items(rendered)
        self.assertEqual(len(items), len(outputs))
        for (attributes, classes, text), output in zip(items, outputs):
            href = re.search(r'\bhref="([^"]*)"', attributes).group(1)
            self.assertEqual(href, reverse("nice_lite:volume_download", args=[output["path"]]))
            self.assertIn(f'data-volume-download-state="{output["state"]}"', attributes)
            self.assertEqual("hidden" in classes, output["state"] != 1)
        self.assertEqual([text for _a, _c, text in items], ["raw (.mrc)", "lowpass (.mrc)"] * 2)

        # "all volumes" still archives every state and type the viewer lists.
        self.assertEqual(rendered.count('name="src"'), len(outputs))
        for output in outputs:
            self.assertIn(f'<input type="hidden" name="src" value="{output["path"]}">', rendered)

    def test_volume_viewer_with_one_volume_offers_only_the_download_button(self):
        rendered = render_to_string("includes/_cls3D_volume_viewer.html", {
            "volume_outputs": [self._volume_output("volpath", "recvol_state01.mrc")],
            "volume_kinds": [],
        })

        self.assertIn("data-volume-download-link", rendered)
        self.assertNotIn("data-volume-download-toggle", rendered)
        self.assertNotIn("data-volume-download-menu", rendered)
        self.assertNotIn("data-volume-download-item", rendered)
        self.assertNotIn(reverse("nice_lite:volume_zip"), rendered)

    def test_volume_download_script_selectors_each_find_one_element(self):
        # Every option carries data-volume-download (its URL), so a querySelector on that
        # name found the first option instead of the control and the caret never opened.
        script = (
            Path(__file__).resolve().parents[1] / "static" / "nice_lite" / "molstar_volume_viewer.js"
        ).read_text(encoding="utf-8")
        download_section = script[script.index("// Download control"):script.index("// Hidden stage panels")]
        selectors = set(re.findall(r'querySelector\("\[([\w-]+)\]"\)', download_section))
        self.assertIn("data-volume-download-control", selectors)

        rendered = render_to_string("includes/_cls3D_volume_viewer.html", {
            "volume_outputs": [
                self._volume_output("volpath", "recvol_state01.mrc"),
                self._volume_output("lppath", "recvol_state01_lp.mrc"),
            ],
            "volume_kinds": [{"key": "volpath", "label": "raw"}, {"key": "lppath", "label": "lowpass"}],
        })
        tags = re.findall(r"<[a-zA-Z][^>]*>", rendered)
        for attribute in sorted(selectors):
            with self.subTest(attribute=attribute):
                matches = [tag for tag in tags if re.search(rf"\s{attribute}(?=[\s=/>])", tag)]
                self.assertEqual(len(matches), 1, matches)

    def test_volume_download_script_never_uses_the_viewer_copy(self):
        script_path = (
            Path(__file__).resolve().parents[1]
            / "static" / "nice_lite" / "molstar_volume_viewer.js"
        )
        script = script_path.read_text(encoding="utf-8")
        start = script.index("function initializeVolumeDownload(root)")
        download_control = script[start:script.index("// Hidden stage panels", start)]

        self.assertIn("dataset.volumeDownload", download_control)
        # Menu items follow the displayed option's state and kind, not its Mol* URL.
        self.assertIn("dataset.volumeDownloadState === option.dataset.volumeState", download_control)
        self.assertIn("dataset.volumeDownloadKind === option.dataset.volumeKind", download_control)
        self.assertNotIn("option.value", download_control)
        self.assertNotIn("sourceSelect.value", download_control)
        self.assertNotIn("Blob", script)
        self.assertNotIn("createObjectURL", script)
        self.assertIn("initializeVolumeDownload(root);", script)
