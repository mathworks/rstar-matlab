function rstardoc()
% RSTARDOC open Rstar documentation

%   Copyright 2026 The MathWorks, Inc.

here = fileparts(mfilename('fullpath'));
open(fullfile(here,"..","doc","index.html"))

end