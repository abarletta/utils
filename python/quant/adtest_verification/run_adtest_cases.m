function run_adtest_cases(inFile, outFile)
%RUN_ADTEST_CASES Run MATLAB's adtest on the cases written by verify_adtest.py.
%   RUN_ADTEST_CASES(INFILE, OUTFILE) loads the cell array CASES from INFILE,
%   calls adtest for each case and saves outputs, error identifiers and the
%   text of every warning issued to OUTFILE.
%
%   Each case is first run with four outputs.  If that call errors, it is
%   rerun with three outputs (CV is only computed when requested), and the
%   identifier of the four-output error is stored in CVERRID.

S = load(inFile);
cases = S.cases;
N = numel(cases);

H = nan(N,1); P = nan(N,1); STAT = nan(N,1); CV = nan(N,1);
ERRID = repmat({''}, N, 1);
ERRMSG = repmat({''}, N, 1);
CVERRID = repmat({''}, N, 1);
WARNTEXT = repmat({''}, N, 1);
ELAPSED = nan(N,1);

warning('on', 'all');
warning('off', 'backtrace');
warning('off', 'verbose');

for k = 1:N
    c = cases{k};
    x = c.x; %#ok<NASGU> used inside evalc
    args = buildArgs(c); %#ok<NASGU>

    seedCase(c);
    tic;
    try
        T = evalc('[h,p,s,cv] = adtest(x, args{:});');
        ELAPSED(k) = toc;
        H(k) = h; P(k) = p; STAT(k) = s; CV(k) = cv;
        WARNTEXT{k} = T;
    catch ME4
        seedCase(c);
        try
            T = evalc('[h,p,s] = adtest(x, args{:});');
            ELAPSED(k) = toc;
            H(k) = h; P(k) = p; STAT(k) = s;
            WARNTEXT{k} = T;
            CVERRID{k} = ME4.identifier;
        catch ME
            ERRID{k} = ME.identifier;
            ERRMSG{k} = ME.message;
        end
    end
end

save(outFile, 'H', 'P', 'STAT', 'CV', 'ERRID', 'ERRMSG', 'CVERRID', 'WARNTEXT', 'ELAPSED', '-v7');
end

function seedCase(c)
if c.has_seed
    rng(double(c.seed), 'twister');
end
end

function args = buildArgs(c)
args = {};
switch c.dist_kind
    case 'name'
        args = [args, {'Distribution', c.dist_name}];
    case 'object'
        names = cellstr(c.dist_param_names);
        vals = double(c.dist_param_values);
        nv = cell(1, 2*numel(names));
        nv(1:2:end) = names;
        nv(2:2:end) = num2cell(vals);
        args = [args, {'Distribution', makedist(c.dist_name, nv{:})}];
    case 'value'
        args = [args, {'Distribution', c.dist_value}];
    case 'default'
        % no Distribution argument
end
if c.has_alpha
    args = [args, {'Alpha', c.alpha}];
end
if c.has_mctol
    args = [args, {'MCTol', c.mctol}];
end
if c.has_asymptotic
    args = [args, {'Asymptotic', logical(c.asymptotic)}];
end
end
