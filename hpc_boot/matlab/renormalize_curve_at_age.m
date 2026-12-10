function [renorm_curve, age_out, warning_msg] = renormalize_curve_at_age(age, norm_curve, target_age)
% RENORMALIZE_CURVE_AT_AGE  Re-anchors a [0,1] maturation curve at a start age.
%   [renorm_curve, age_out, warning_msg] = renormalize_curve_at_age(age, norm_curve, target_age): rescales
%   the curve from target_age on, to 0 at target_age and 1 at its peak (first point > 0.999). Empty, with
%   warning_msg, if target_age is out of range, no peak follows it, the peak is at it, or the segment is flat.

    renorm_curve = []; age_out = []; warning_msg = '';
    peak_thresh = 0.999;
    age = age(:); norm_curve = norm_curve(:);

    if target_age < min(age) || target_age > max(age)
        warning_msg = sprintf('target age %.3g outside range [%.3g, %.3g]', ...
                              target_age, min(age), max(age));
        return
    end

    [~, age_idx] = min(abs(age - target_age));
    peak_idx = find(norm_curve(age_idx:end) > peak_thresh, 1);
    if isempty(peak_idx); warning_msg = 'no peak (>.999) after target age'; return; end
    peak_idx = peak_idx + age_idx - 1;
    if peak_idx == age_idx; warning_msg = 'peak at target age'; return; end

    seg     = norm_curve(age_idx:end);
    age_out = age(age_idx:end);
    lo = seg(1); hi = norm_curve(peak_idx);
    if hi == lo; warning_msg = 'constant segment, cannot renormalize'; return; end
    renorm_curve = (seg - lo) / (hi - lo);
end
