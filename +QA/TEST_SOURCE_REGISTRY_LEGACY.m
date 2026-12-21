function report = TEST_SOURCE_REGISTRY_LEGACY()
% "TEST_SOURCE_REGISTRY_LEGACY" checks density sources, overlay and labels.
% ----------------------------------------------------------------------- %
%
% Outputs:
%     report: Case names and pass flags. Fixtures use tempname and are...
%         ...removed on exit. A failed case stops with...
%         ...sootMosaic:QA:SourceRegistryLegacyFailed
% ----------------------------------------------------------------------- %

folder = tempname;
[ok, message] = mkdir(folder);
if ~ok, error('sootMosaic:QA:SourceRegistryLegacyFailed', '%s', message); end
selector = getenv('SOOTMOSAIC_SOURCES_LOCAL');
cleanup = onCleanup(@() restore(folder, selector));
setenv('SOOTMOSAIC_SOURCES_LOCAL', '');
root = fileparts(fileparts(mfilename('fullpath')));
data_root = fullfile(folder, 'data');
cache = fullfile(folder, '.sootmosaic-cache', 'main_valid');
mkdir(data_root);
mkdir(cache);
effective_density_data = struct('condition_id', 'synthetic');
metadata = struct('note', 'synthetic');
legacy_cache = fullfile(cache, 'effective_density_validation_data.mat');
new_cache = fullfile(cache, 'inv_tandem_effective_density.mat');
save(legacy_cache, 'effective_density_data', 'metadata');
opts = struct('ReturnStruct', true, 'DataRoot', data_root, ...
    'ReuseCache', true, 'Caller', 'REGISTRY_TEST', 'Strict', true);
tests = {@registry_entries, @legacy_cache_only, @new_cache_resolves, ...
    @example_default, @overlay_selector, @overlay_precedence, ...
    @overlay_refusal, @ignored_overlay, @density_labels};
names = {'Distinct files and cache paths for the two entries', ...
    'A legacy-only cache does not satisfy the new source', ...
    'The new source resolves from its own cache', ...
    'The validation example default keeps its file', ...
    'Environment selector names the overlay', ...
    'Explicit overlay choice outranks the selector', ...
    'Missing overlay file is refused', ...
    'Local overlay files are ignored by version control', ...
    'The density table keeps source labels and its condition IDs'};
pass = false(size(tests));
for k = 1:numel(tests)
    try
        tests{k}();
        pass(k) = true;
    catch err
        fprintf('FAIL %s (%s) %s\n', names{k}, err.identifier, err.message);
    end
    if pass(k), label = 'PASS'; else, label = 'FAIL'; end
    fprintf('%s %s\n', label, names{k});
end
report = struct('name', names(:), 'pass', num2cell(pass(:)));
if ~all(pass)
    error('sootMosaic:QA:SourceRegistryLegacyFailed', '%d cases failed.', sum(~pass));
end

    function registry_entries()
        registry = jsondecode(fileread(fullfile(root, 'config', 'sources', ...
            'sources.json')));
        new = registry.inv_effective_density;
        old = registry.legacy_effective_density_2025;
        check(~strcmp(new.file, old.file) && ~strcmp(new.cache_file, old.cache_file));
        check(strcmp(new.file, ...
            'experimental_effective_density/inv_tandem_effective_density.mat'));
        check(strcmp(new.cache_file, ...
            '../.sootmosaic-cache/main_valid/inv_tandem_effective_density.mat'));
        check(strcmp(old.file, ...
            'experimental_effective_density/effective_density_validation_data.mat'));
        check(strcmp(old.producer, 'UTILS.NORMALIZE_EFFECTIVE_DENSITY_DATA'));
        check(strcmp(old.note, 'Kept for comparison, not a default of any task'));
        check(isequal(new.variables, old.variables));
        % Strict reading accepts both entries against the dictionary
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), opts);
        check(strcmp(source.id, 'legacy_effective_density_2025'));
    end

    function legacy_cache_only()
        expect(@() UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'inv_effective_density'), opts), ...
            'sootMosaic:REGISTRY_TEST:MissingFile');
        [data, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), opts);
        check(isequal(data.effective_density_data, effective_density_data));
        check(same_file(source.resolved_file, legacy_cache));
    end

    function new_cache_resolves()
        save(new_cache, 'effective_density_data', 'metadata');
        removal = onCleanup(@() delete(new_cache));
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'inv_effective_density'), opts);
        check(same_file(source.resolved_file, new_cache));
        [~, old] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), opts);
        check(same_file(old.resolved_file, legacy_cache));
    end

    function example_default()
        cfg = jsondecode(fileread(fullfile(root, 'config', 'main_valid', ...
            'main_valid_config.example.json')));
        check(strcmp(cfg.sources.effective_density.file, ['../../data/' ...
            'experimental_effective_density/effective_density_validation_data.mat']));
        check(~isfield(cfg.sources.effective_density, 'source_id'));
        main = jsondecode(fileread(fullfile(root, 'config', 'main_inv', ...
            'main_inv_config.example.json')));
        check(strcmp(main.outputs.source_id, 'inv_effective_density'));
    end

    function overlay_selector()
        overlay = fullfile(folder, 'overlay_selected.json');
        write_text(overlay, jsonencode(struct('legacy_effective_density_2025', ...
            struct('doi', '10.0000/selected'))));
        setenv('SOOTMOSAIC_SOURCES_LOCAL', overlay);
        selected = onCleanup(@() setenv('SOOTMOSAIC_SOURCES_LOCAL', ''));
        [~, source, provenance] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), opts);
        check(strcmp(source.doi, '10.0000/selected'));
        check(strcmp(provenance.files(end).sha256, UTILS.FILE_SHA256(overlay)));
        clear selected
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), opts);
        check(isempty(source.doi));
    end

    function overlay_precedence()
        overlay = fullfile(folder, 'overlay_ignored.json');
        write_text(overlay, jsonencode(struct('legacy_effective_density_2025', ...
            struct('doi', '10.0000/ignored'))));
        setenv('SOOTMOSAIC_SOURCES_LOCAL', overlay);
        selected = onCleanup(@() setenv('SOOTMOSAIC_SOURCES_LOCAL', ''));
        none = opts;
        none.LocalFile = '';
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), none);
        check(isempty(source.doi));
        other = fullfile(folder, 'overlay_explicit.json');
        write_text(other, jsonencode(struct('legacy_effective_density_2025', ...
            struct('doi', '10.0000/explicit'))));
        explicit = opts;
        explicit.LocalFile = other;
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), explicit);
        check(strcmp(source.doi, '10.0000/explicit'));
        % A selector that names a missing file does not stop an explicit choice
        setenv('SOOTMOSAIC_SOURCES_LOCAL', fullfile(folder, 'absent.json'));
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), explicit);
        check(strcmp(source.doi, '10.0000/explicit'));
        [~, source] = UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), none);
        check(isempty(source.doi));
    end

    function overlay_refusal()
        setenv('SOOTMOSAIC_SOURCES_LOCAL', fullfile(folder, 'absent.json'));
        selected = onCleanup(@() setenv('SOOTMOSAIC_SOURCES_LOCAL', ''));
        expect(@() UTILS.LOAD_DATASET_SOURCE( ...
            struct('source_id', 'legacy_effective_density_2025'), opts), ...
            'sootMosaic:LOAD_DATASET_SOURCE:MissingOverlay');
    end

    function ignored_overlay()
        text = fileread(fullfile(root, '.gitignore'));
        check(contains(text, 'config/sources/sources.local*.json'));
    end

    function density_labels()
        % Four synthetic groups in the order of the density source
        dist_grp = repmat(struct('da', [100; 150], 'd_mode', [110; 170], ...
            'd_gm', [112; 172], 'sigma_g', [1.2; 1.3], ...
            'rho_eff', [600; 450]), 4, 1);
        test_condition = {'Lo'; 'Mod'; 'Hi'; 'Ex'};
        ids = ["low_agglomeration"; "moderate_collapse"; ...
            "high_agglomeration"; "extensive_collapse"];
        labeled = fullfile(folder, 'labeled_source.mat');
        unlabeled = fullfile(folder, 'unlabeled_source.mat');
        save(labeled, 'dist_grp', 'test_condition');
        save(unlabeled, 'dist_grp');
        % Labels of the source are copied unchanged
        t = UTILS.NORMALIZE_EFFECTIVE_DENSITY_DATA(labeled, ...
            fullfile(folder, 'labeled_table.mat'));
        check(isequal(unique(t.condition_label, 'stable'), ...
            string(test_condition)));
        check(isequal(unique(t.condition_id, 'stable'), ids));
        % A source without labels takes the default labels
        t = UTILS.NORMALIZE_EFFECTIVE_DENSITY_DATA(unlabeled, ...
            fullfile(folder, 'unlabeled_table.mat'));
        check(isequal(unique(t.condition_label, 'stable'), ...
            ["Low agglomeration"; "Moderate flocculation"; ...
            "High agglomeration"; "Extreme flocculation"]));
        check(isequal(unique(t.condition_id, 'stable'), ids));
    end
end

function same = same_file(a, b)
% Comparing canonical file names
same = strcmpi(char(java.io.File(a).getCanonicalPath()), ...
    char(java.io.File(b).getCanonicalPath()));
end

function write_text(file, value)
fid = fopen(file, 'wb');
if fid < 0
    error('sootMosaic:QA:SourceRegistryLegacyFailed', 'Could not write a fixture.');
end
cleanup = onCleanup(@() fclose(fid));
fwrite(fid, value, 'char');
end

function expect(fun, identifier)
caught = false;
try
    fun();
catch err
    caught = strcmp(err.identifier, identifier);
end
check(caught);
end

function check(condition)
if ~isscalar(condition) || ~condition
    error('sootMosaic:QA:SourceRegistryLegacyFailed', 'A check failed.');
end
end

function restore(folder, selector)
setenv('SOOTMOSAIC_SOURCES_LOCAL', selector);
if isfolder(folder), rmdir(folder, 's'); end
end
