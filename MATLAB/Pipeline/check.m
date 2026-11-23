function [pass, fail] = check(ok, msg, pass, fail)
% CHECK  Record and print one PASS/FAIL line of the synthetic test.
if ok
    fprintf('  PASS  %s\n', msg); pass{end+1} = msg;
else
    fprintf('  FAIL  %s\n', msg); fail{end+1} = msg;
end
end
