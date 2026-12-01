import os
import tempfile

from django.http  import HttpRequest
from django.test  import TestCase
from django.utils import timezone

from ..data_structures.project import Project
from ..models                  import ProjectModel
from ..models                  import WorkspaceModel


class ProjectTest(TestCase):

  test_project_name = "testproject"
  test_project_desc = "test project description"
  test_project_dirc = "/tmp"

  def _assert_project_fields(self, project):
    self.assertEqual(project.name, self.test_project_name)
    self.assertEqual(project.desc, self.test_project_desc)
    self.assertEqual(project.dirc, self.test_project_dirc)


  def setUp(self):
    project = ProjectModel.objects.create(
      name=self.test_project_name,
      desc=self.test_project_desc,
      dirc=self.test_project_dirc,
      date=timezone.now(),
    )
    WorkspaceModel.objects.create(proj=project)
    WorkspaceModel.objects.create(proj=project)


  def test_project_init(self):
    project = Project()
    self.assertEqual(project.id, 0)


  def test_project_init_by_request(self):
    request = HttpRequest()
    request.POST["selected_project_id"] = "1"
    project = Project(request=request)
    self._assert_project_fields(project)
  

  def test_project_init_by_id(self):
    project = Project(project_id=1)
    self._assert_project_fields(project)


  def test_project_new(self):
    with tempfile.TemporaryDirectory() as tmpdirc:
      request = HttpRequest()
      request.POST["new_project_name"] = self.test_project_name
      request.POST["new_project_dirc"] = tmpdirc
      project = Project()
      project.new(request)
      self.assertEqual(project.id, 2)
      self.assertEqual(project.name, self.test_project_name)


  def test_project_trash(self):
    with tempfile.TemporaryDirectory() as tmpdirc:
      request = HttpRequest()
      request.POST["new_project_name"] = self.test_project_name
      request.POST["new_project_dirc"] = tmpdirc
      project = Project()
      project.new(request)
      self.assertEqual(project.id, 2)
      self.assertTrue(project.ensureTrashfolder(), "failed to generate trash folder")


  def test_project_workspaces_list_contains_existing_workspace(self):
    project = Project(project_id=1)
    workspace_ids = [workspace.id for workspace in project.workspaces_list]
    self.assertIn(1, workspace_ids, "project workspaces_list missing workspace 1")
    self._assert_project_fields(project)
  

  def test_project_workspaces_list_excludes_missing_workspace(self):
    project = Project(project_id=1)
    workspace_ids = [workspace.id for workspace in project.workspaces_list]
    self.assertNotIn(3, workspace_ids, "project workspaces_list unexpectedly contains workspace 3")
    self._assert_project_fields(project)


class ProjectAccessTest(TestCase):
  """Project owns the project guard: who may open it and which paths lie inside it."""

  def setUp(self):
    self.tmpdir = tempfile.TemporaryDirectory()
    self.addCleanup(self.tmpdir.cleanup)
    self.root = os.path.realpath(os.path.join(self.tmpdir.name, "project"))
    self.outside = os.path.realpath(os.path.join(self.tmpdir.name, "outside"))
    os.makedirs(os.path.join(self.root, "job"))
    os.makedirs(self.outside)
    self.volume = os.path.join(self.root, "job", "recvol_state01.mrc")
    with open(self.volume, "wb") as volume_file:
      volume_file.write(b"map")
    with open(os.path.join(self.outside, "other.mrc"), "wb") as other_file:
      other_file.write(b"other")
    os.symlink(os.path.join(self.outside, "other.mrc"), os.path.join(self.root, "job", "link.mrc"))
    self.projectmodel = ProjectModel.objects.create(
      name="accessproject", desc="", dirc=self.root, date=timezone.now(),
    )
    WorkspaceModel.objects.create(proj=self.projectmodel, user="owner")


  def test_is_accessible_to_the_workspace_owner_only(self):
    project = Project(id=self.projectmodel.id)
    self.assertTrue(project.is_accessible_to("owner"))
    self.assertFalse(project.is_accessible_to("someone_else"))
    self.assertFalse(Project().is_accessible_to("owner"))


  def test_contained_path_accepts_paths_inside_the_root(self):
    project = Project(id=self.projectmodel.id)
    self.assertEqual(project.contained_path(self.volume), self.volume)
    self.assertEqual(project.contained_path("job/recvol_state01.mrc"), self.volume)
    self.assertEqual(project.contained_path("  job/recvol_state01.mrc  "), self.volume)


  def test_contained_path_refuses_paths_outside_the_root(self):
    project = Project(id=self.projectmodel.id)
    self.assertIsNone(project.contained_path(""))
    self.assertIsNone(project.contained_path("   "))
    self.assertIsNone(project.contained_path(None))
    self.assertIsNone(project.contained_path("../outside/other.mrc"))
    self.assertIsNone(project.contained_path(os.path.join(self.outside, "other.mrc")))
    self.assertIsNone(project.contained_path("job/link.mrc"))


  def test_contained_path_refuses_everything_without_a_root(self):
    self.assertIsNone(Project().contained_path(self.volume))
