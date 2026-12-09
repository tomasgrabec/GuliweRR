classdef OnceWarning
%%% OnceWarning — "shown once per session" warnings that stay once in a parallel sweep
%%%
%%% A once-per-session warning is issued while its ID is 'on' and then switched 'off'
%%% (warning('on', id) re-enables it). MATLAB keeps the warning state per THREAD, so in
%%% a thread-pool parfor every worker has its own copy: without help, such a warning
%%% prints once per pool worker (12x on a 12-worker pool).
%%%
%%% The parallel loops (CalcCommon.forEachElement, SensitivityAnalysis) therefore run
%%% each item "deferred": the worker starts from the client's warning state, a once-
%%% warning raised there is only recorded, and after the loop the client issues each
%%% recorded warning whose ID is still 'on' in the client — once, and switches it off.
%%% Serial code is unaffected: issue() warns directly, as before.
%%%
%%% Usage at a warning site:
%%%     OnceWarning.issue('Class:method:id', 'fmt %g ...', args...)
%%% Usage around a parfor body (pending = cell(nItems, 1) before the loop):
%%%     OnceWarning.beginDeferred(ws);          % ws = warning; taken before the loop
%%%     ... per-item work ...
%%%     pending{i} = OnceWarning.endDeferred();
%%% and after the loop:  OnceWarning.flush(pending)
%%%
%%% The deferral flag and the record live in a persistent variable, which MATLAB keeps
%%% per thread-pool worker, separate from the client's.
%%%
%%% GuliweRR v6.0

    methods (Static)
        function issue(id, fmt, varargin)
        %%% Issue a once-per-session warning: warn (or record, inside a deferred item) and switch the ID off
        %%% >> OnceWarning.issue(id, fmt, args...)
        %%%
        %%% INPUT:  1. id      .. warning identifier, e.g. 'GreenSolver:calc:tinyEta'
        %%%         2. fmt     .. format string, as for warning()
        %%%         3. varargin .. format arguments
        %%%
        %%% Does nothing while the ID is 'off'.
            if ~strcmp(warning('query', id).state, 'on')
                return
            end
            if OnceWarning.store('isDeferring')
                OnceWarning.store('add', id, sprintf(fmt, varargin{:}));
            else
                warning(id, fmt, varargin{:});
            end
            warning('off', id);
        end

        function beginDeferred(ws)
        %%% Start a deferred parallel item on a worker: the client's warning state, an empty record
        %%% >> OnceWarning.beginDeferred(ws)
        %%%
        %%% INPUT:  1. ws .. the client's warning state, ws = warning, taken before the loop
            warning(ws);
            OnceWarning.store('begin');
        end

        function pending = endDeferred()
        %%% End a deferred item: return its recorded warnings, stop deferring
        %%% >> pending = OnceWarning.endDeferred()
        %%%
        %%% OUTPUT: pending .. {n x 2} cell of {id, message}, in the order raised
            pending = OnceWarning.store('end');
        end

        function flush(pendingCell)
        %%% Issue, on the client, the warnings recorded by deferred items (each ID at most once)
        %%% >> OnceWarning.flush(pendingCell)
        %%%
        %%% INPUT:  1. pendingCell .. cell of endDeferred outputs, one per item (empty ones allowed)
            for k = 1:numel(pendingCell)
                p = pendingCell{k};
                for j = 1:size(p, 1)
                    OnceWarning.issue(p{j, 1}, '%s', p{j, 2});
                end
            end
        end
    end

    methods (Static, Access = private)
        function out = store(action, id, msg)
        %%% Per-thread deferral flag and record (persistent: separate on each pool worker)
            persistent deferring pending
            if isempty(deferring)
                deferring = false;
                pending   = cell(0, 2);
            end
            out = [];
            switch action
                case 'isDeferring'
                    out = deferring;
                case 'begin'
                    deferring = true;
                    pending   = cell(0, 2);
                case 'add'
                    pending(end + 1, :) = {id, msg};
                case 'end'
                    out       = pending;
                    deferring = false;
                    pending   = cell(0, 2);
            end
        end
    end
end
