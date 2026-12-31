%% compute_random_starts.m - Assignment 1.1, punto 5
%
% Per ogni problema e dimensione seleziona il minimo convergente ottenuto
% con derivate esatte. Usa quel punto per generare il punto iniziale casuale
% richiesto dal punto 5.
%
% Salva in results/point5/random_starts.mat le variabili starts, seed,
% n_values ed experiments.

clear;
clc;
setup_project();

%% Elenco degli esperimenti

% Dimensioni e metodi considerati nel progetto.
n_values = [2, 1e3, 1e5];
experiments = {
    'nondiag', {'modified_newton', 'truncated_newton'};
    'diag',    {'modified_newton', 'ncg_pr'}
};

%% Seed casuale

% Matricola minima del gruppo, usata per rendere riproducibili i punti.
seed = 348736;
if isempty(seed)
    error('Impostare seed con la matricola minima del gruppo.');
end

%% Carica i risultati esatti del punto 3

% Individua la cartella principale del progetto e il file prodotto da
% run_exact.m.
project_root = fileparts(which('setup_project'));
exact_file = fullfile(project_root, 'results', 'exact_results.mat');
if ~isfile(exact_file)
    error('Eseguire prima run_exact. File non trovato: %s', exact_file);
end

data = load(exact_file, 'results');
exact_results = data.results;

%% Seleziona i minimi e genera i punti iniziali casuali

% Inizializza il generatore con il seed una sola volta prima di randn.
rng(seed);
starts = struct([]);

% Stampa l'intestazione della tabella dei punti generati.
fprintf('problem  n        method             seed      ||g_exact||      distance\n');

% Elabora un problema alla volta.
for p = 1:size(experiments, 1)

    problem = feval(['config_', experiments{p, 1}]);
    fprintf('\nProblema: %s\n', problem.name);

    % Per ogni problema genera un punto iniziale per ciascuna dimensione.
    for n = n_values

        % Legge il punto iniziale suggerito dalla configurazione del problema.
        xbar = problem.x0(n);

        % Cerca il risultato esatto convergente con gradiente di norma minima
        % per lo stesso problema e la stessa dimensione.
        best_index = 0;
        best_gradnorm = Inf;

        for r = 1:numel(exact_results)

            exact_run = exact_results(r);
            same_problem = strcmp(exact_run.problem, problem.name);
            same_dimension = exact_run.config.n == n;
            has_converged = exact_run.converged_exact;
            has_smaller_gradient = exact_run.exact_gradnorm < best_gradnorm;

            % Aggiorna il candidato se problema e dimensione coincidono,
            % l'esecuzione e' convergente e il gradiente ha norma minore.
            if same_problem && same_dimension && has_converged && has_smaller_gradient
                best_index = r;
                best_gradnorm = exact_run.exact_gradnorm;
            end
        end

        % Interrompe lo script se non esiste un risultato esatto convergente.
        if best_index == 0
            error('Nessun minimo esatto convergente trovato per %s, n=%d.', problem.name, n);
        end

        % Estrae il minimo selezionato e il metodo che lo ha prodotto.
        xk = exact_results(best_index).xk;
        method = exact_results(best_index).config.method;

        % Calcola la distanza da xbar e genera x0 secondo la distribuzione
        % normale prescritta dal punto 5.
        distance = norm(xbar - xk);
        x0 = xbar + sqrt(distance / 3) * randn(n, 1);

        % Aggiunge un elemento a starts per questa coppia problema-dimensione.
        start_index = numel(starts) + 1;
        starts(start_index).problem = problem.name;
        starts(start_index).n = n;
        starts(start_index).method = method;
        starts(start_index).xbar = xbar;
        starts(start_index).xk = xk;
        starts(start_index).distance = distance;
        starts(start_index).x0 = x0;

        % Stampa il riepilogo del punto iniziale generato.
        fprintf('%-8s n=%-7d method=%-18s ', problem.name, n, method);
        fprintf('seed=%-8d ||g_exact||=%-15.3e distance=%.3e\n', seed, best_gradnorm, distance);
    end
end

%% Salva i risultati

% Crea la cartella di output se non e' gia' presente.
output_dir = fullfile(project_root, 'results', 'point5');
if ~isfolder(output_dir)
    mkdir(output_dir);
end

% Salva le strutture e i parametri usati per generare i punti.
output_file = fullfile(output_dir, 'random_starts.mat');
save(output_file, 'starts', 'seed', 'n_values', 'experiments');
fprintf('Punti iniziali casuali salvati in %s\n', output_file);

%% Contenuto di random_starts.mat
% Il MAT-file contiene quattro variabili:
%   starts: array di struct con un elemento per ogni coppia problema-n.
%     starts(k).problem   nome del problema, 'diag' oppure 'nondiag'.
%     starts(k).n         dimensione del problema.
%     starts(k).method    metodo che ha prodotto il minimo selezionato.
%     starts(k).xbar      punto suggerito, restituito da problem.x0(n).
%     starts(k).xk        minimo esatto convergente selezionato.
%     starts(k).distance  norm(xbar - xk), usata nella formula casuale.
%     starts(k).x0        punto iniziale casuale generato.
%   seed: matricola usata per inizializzare il generatore casuale.
%   n_values: vettore delle dimensioni usate.
%   experiments: tabella cell 2x2; in ogni riga, la prima colonna contiene
%                il nome del problema e la seconda la cella con i metodi.
