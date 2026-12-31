%% run_random.m - Assignment 1.1, point 5
%
% Esegue i metodi selezionati a partire dai punti casuali generati da
% compute_random_starts.m. Per ogni problema e dimensione usa lo stesso x0
% nei casi con derivate esatte e nei casi con differenze finite.
% I parametri dei metodi seguono il punto 3; i passi FD seguono il punto 4.
%
% Output: results/point5/random_results.mat, che contiene
%     results = array di struct, un elemento per ogni esecuzione riuscita;
%     failed  = cell array con le esecuzioni interrotte da un errore.

clear;
clc;
setup_project();

%% Elenco degli esperimenti

% Dimensioni e metodi inclusi negli esperimenti del punto 5.
n_values = [2, 1e3, 1e5];
experiments = {
    'nondiag', {'modified_newton', 'truncated_newton'};
    'diag',    {'modified_newton', 'ncg_pr'}
};

%% Carica i punti iniziali casuali

% Individua la cartella principale del progetto e carica il MAT-file
% generato da compute_random_starts.m.
project_root = fileparts(which('setup_project'));
starts_file = fullfile(project_root, 'results', 'point5', 'random_starts.mat');
if ~isfile(starts_file)
    error('Run compute_random_starts first. File not found: %s', starts_file);
end

data = load(starts_file, 'starts', 'seed', 'n_values');
starts = data.starts;
seed = data.seed;

% Verifica che il file contenga il seed e usi le dimensioni configurate.
% In questo modo si evita di usare punti iniziali di un'altra configurazione.
if isempty(seed)
    error('The random-start file contains an empty seed.');
end
if ~isequal(data.n_values, n_values)
    error('The dimensions in the random-start file do not match run_random.');
end

%% Esegue tutti gli esperimenti

% Le esecuzioni riuscite vengono salvate in results. Gli errori intercettati
% durante le singole esecuzioni vengono salvati in failed. Il timer misura
% il tempo complessivo dello script.
results = struct([]);
failed = {};
t_start = tic;

% Elabora un problema alla volta per stampare conteggi separati per diag e nondiag.
for p = 1:size(experiments, 1)

    problem = feval(['config_', experiments{p, 1}]);
    methods = experiments{p, 2};
    tuned_fd_file = ['tuned_fd_', problem.name];
    problem_attempts = 0;
    problem_converged = 0;

    fprintf('\nProblem: %s\n', problem.name);

    % Esegue tutti i metodi assegnati al problema corrente.
    for m = 1:numel(methods)

        method = methods{m};

        % Esegue il metodo per tutte le dimensioni configurate.
        for n = n_values

            % Cerca in starts il punto casuale generato per questo problema
            % e questa dimensione. Deve esserci esattamente una corrispondenza.
            start_index = find(strcmp({starts.problem}, problem.name) & [starts.n] == n);
            if numel(start_index) ~= 1
                error('Expected one random start for %s, n=%d.', problem.name, n);
            end
            x0 = starts(start_index).x0;%nuovo punto calcolato prima

            % Usa gli stessi parametri dell'algoritmo del punto 3.
            params = get_params(problem.name, method, n);

            % NCG usa la Hessiana solo quando è selezionato il precondizionatore
            % hess_diag. In caso contrario, il caso fd_hess non è necessario.
            uses_hessian = ~strcmp(method, 'ncg_pr') || strcmp(params.precond, 'hess_diag');

            % Ogni riga definisce un'esecuzione: tipo di derivata, passo
            % del gradiente e passo della Hessiana. Il caso exact usa le
            % derivate esatte. Le funzioni di taratura forniscono i passi
            % solo ai casi FD; nel caso exact i passi restano NaN e
            % derivative_type resta 'exact'.
            cases = {};
            cases(end + 1, :) = {'exact', NaN, NaN};

            % fd_hess usa il gradiente esatto e la Hessiana calcolata con FD.
            if uses_hessian
                [~, h_hess] = feval(tuned_fd_file, method, n, 'fd_hess');
                cases(end + 1, :) = {'fd_hess', NaN, h_hess};
            end

            % fd_both usa passi FD per gradiente e Hessiana. Se il metodo
            % non usa la Hessiana, h_hess non è applicabile.
            [h_grad, h_hess] = feval(tuned_fd_file, method, n, 'fd_both');
            if ~uses_hessian
                h_hess = NaN;
            end
            cases(end + 1, :) = {'fd_both', h_grad, h_hess};

            % Esegue ogni caso di derivazione dallo stesso punto iniziale casuale.
            for c = 1:size(cases, 1)

                % Prepara la configurazione richiesta da run_experiment.
                % NaN indica un passo che il caso corrente non utilizza.
                config.method = method;
                config.n = n;
                config.derivative_type = cases{c, 1};
                config.start_type = 'random';
                config.h_grad = cases{c, 2};
                config.h_hess = cases{c, 3};
                config.seed = seed;
                config.store_xseq = (n == 2);
                problem_attempts = problem_attempts + 1;

                % Esegue il caso corrente. Se si verifica un errore, registra
                % problema, configurazione e messaggio, poi passa al caso seguente.
                try
                    result = run_experiment(problem, config, params, x0);
                catch ME
                    failed(end + 1, :) = {problem.name, config, ME.message};
                    fprintf('%-8s %-17s n=%-7d ERROR: %s\n', problem.name, method, n, ME.message);
                    continue;
                end

                % Salva la struct restituita da run_experiment, come avviene
                % in run_exact.m e run_fd.m.
                if isempty(results)
                    results = result;
                else
                    results(end + 1) = result;
                end

                % Conta la convergenza secondo il criterio sul gradiente
                % esatto riportato da run_experiment.
                if result.converged_exact
                    problem_converged = problem_converged + 1;
                end

                % Usa lo stesso formato di stampa per esecuzione di run_exact.m.
                fprintf('%-8s %-17s n=%-7d iters=%4d  ||g_exact||=%.2e  conv=%d  t=%.3fs\n', problem.name, method, n, result.iterations, result.exact_gradnorm, result.converged_exact, result.time);
            end
        end
    end

    % Stampa il numero di tentativi e di esecuzioni convergenti per il problema.
    fprintf('%-8s: %d attempts, %d converged.\n', problem.name, problem_attempts, problem_converged);
end

%% Salva i risultati

% Crea la cartella dei risultati del punto 5 se non esiste.
output_dir = fullfile(project_root, 'results', 'point5');
if ~isfolder(output_dir)
    mkdir(output_dir);
end

output_file = fullfile(output_dir, 'random_results.mat');
% Salva le struct delle esecuzioni riuscite e l'elenco degli errori intercettati.
save(output_file, 'results', 'failed');

% Stampa il numero complessivo di esecuzioni riuscite, gli errori, il tempo
% totale e il percorso del MAT-file salvato.
fprintf('\n%d runs completed, %d failed, total time %.1f s.\n', numel(results), size(failed, 1), toc(t_start));
fprintf('Saved to %s\n', output_file);

%% Struttura delle variabili salvate
% results è un array di struct. Ogni elemento corrisponde a una singola
% esecuzione riuscita di run_experiment. I campi di ogni elemento sono:
%   problem: nome del problema, 'diag' oppure 'nondiag'.
%   config: configurazione dell'esecuzione, con metodo, dimensione,
%           tipo di derivate, tipo di punto iniziale, passi FD, seed e
%           indicazione sulla memorizzazione della sequenza iterativa.
%   params: parametri dell'algoritmo di ottimizzazione.
%   x0:     punto iniziale casuale usato nell'esecuzione.
%   xk:     punto finale restituito dal metodo.
%   fk:     valore della funzione obiettivo in xk.
%   gradnorm: norma del gradiente usato dal metodo in xk.
%   exact_gradnorm: norma del gradiente esatto in xk.
%   iterations: numero di iterazioni eseguite.
%   converged: indicatore di convergenza secondo il gradiente usato dal metodo.
%   converged_exact: indicatore di convergenza valutato con il gradiente esatto.
%   flag:    codice di terminazione restituito dal metodo.
%   time:    tempo di esecuzione del metodo.
%   xseq:    iterati memorizzati; viene richiesto solo per n = 2.
%   btseq:   informazioni sui passi di backtracking.
%   info:    struttura con informazioni aggiuntive restituite dal metodo.
%
% failed è una cell array. Ogni riga registra un'esecuzione che ha generato
% un errore: colonna 1 contiene il nome del problema, colonna 2 la config
% usata e colonna 3 il messaggio dell'errore.
