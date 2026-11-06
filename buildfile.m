% Copyright 2026 The MathWorks, Inc.

function plan = buildfile
%buildfile Define code-check, test, and toolbox-package build tasks.
import matlab.buildtool.tasks.*

plan = buildplan(localfunctions);
plan.DefaultTasks = "package";
plan('check') = CodeIssuesTask(SourceFiles = fullfile('tbx','rstartoolbox'),WarningThreshold = 0);
plan('test') = TestTask('tests', SourceFiles = fullfile('tbx','rstartoolbox'), ...
    TestResults = fullfile("public","results.html"), ...
    CodeCoverageResults=[fullfile("public","coverage.xml"), fullfile("public","coverage.html")]);
% Model-scoped development runs avoid unrelated estimations and coverage.
plan('testLW') = TestTask('tests', Tag='LW');
plan('testLW2023') = TestTask('tests', Tag='LW2023');
plan('testHLW') = TestTask('tests', Tag='HLW');
plan('testHLW2023') = TestTask('tests', Tag='HLW2023');
plan('testShared') = TestTask('tests', Tag='Shared');
plan('testInitialization') = TestTask('tests', Tag='Initialization');

plan('doc') = DocMakerTask(fullfile("tbx","doc","*.md"));
plan('doc').Description = "Generate and validate documentation";

plan("package").Dependencies = ["check", "test", "doc", "generatecontents"];
end

function packageTask(context)
%package Build a toolbox package containing tbx exactly as currently laid out.

v = releaseVersion();

packageFolder = fullfile(context.Plan.RootFolder, "tbx");
releaseFolder = fullfile(context.Plan.RootFolder, "release");
outputFile = fullfile(releaseFolder, "Rstar.mltbx");

if ~isfolder(releaseFolder)
    mkdir(releaseFolder);
end

options = matlab.addons.toolbox.ToolboxOptions( ...
    packageFolder, "5d1f1c81-4b1a-4c9b-9b17-4b436f75e8b6");

mdfiles = dir(fullfile(currentProject().RootFolder,"tbx", "doc", "*.md"));
mdfiles = string(fullfile({mdfiles.folder}, {mdfiles.name}));
[~,idx] = ismember(mdfiles, options.ToolboxFiles);
options.ToolboxFiles(idx) = [];

options.AuthorEmail = "ebenetce@mathworks.com";
options.AuthorName = "Eduard Benet Cerda";
options.AuthorCompany = "MathWorks";
options.ToolboxName = "Rstar";
options.PackageName = "Rstar";
options.ToolboxVersion = v;
options.Summary = "Natural-rate estimators for LW and HLW models.";
options.OutputFile = outputFile;
options.MinimumMatlabRelease = "R2024a";
options.ProductDependencies = ["Econometrics Toolbox", "Optimization Toolbox", "Statistics and Machine Learning Toolbox"];
options.ToolboxGettingStartedGuide = fullfile(context.Plan.RootFolder, 'tbx', 'doc', 'mfiles', 'GettingStarted.m');
matlab.addons.toolbox.packageToolbox(options);
end

function generatecontentsTask(~)

projectRoot = currentProject().RootFolder;
templateFile = fullfile(projectRoot, "Contents.inc");
contentsFile = fullfile(projectRoot, "tbx", "rstartoolbox", "Contents.m");
version = releaseVersion();

dateText = string(datetime("today", Format="dd-MMM-yyyy", Locale="en_US"));

contents = string(fileread(templateFile));
contents = replace(contents, "@VERSION@", version);
contents = replace(contents, "@DATE@", dateText);
if contains(contents, ["@VERSION@", "@DATE@"])
    error("rstar:ContentsTemplate", ...
        "Contents.inc contains an unreplaced release placeholder.")
end

fileId = fopen(contentsFile, "w");
if fileId < 0
    error("rstar:ContentsWrite", "Unable to write %s.", contentsFile)
end
cleanup = onCleanup(@() fclose(fileId));
fprintf(fileId, "%s", contents);
end

function version = releaseVersion()
tag = string(getenv("RSTAR"));
if isempty(regexp(tag,"^v[0-9]+\.[0-9]+\.[0-9]+$","once"))
    error("rstar:build:InvalidVersion","Set RSTAR to a release tag such as v1.2.3 before packaging.");
end
version = extractAfter(tag,"v");
end
