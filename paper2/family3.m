function c = family3(fam)
%FAMILY3  The three families of the results (2026-12-18, user): "natural", "thrust",
% "oneoff". fam = the family a run file carries (natural arcs of main carry their
% regime; 14-day arcs long_natural / long_thrust; burn mode "burn").
fam = string(fam);
c = repmat("natural", size(fam));
c(ismember(fam, ["thrust" "long_thrust"])) = "thrust";
c(ismember(fam, ["oneoff" "burn"])) = "oneoff";
end
