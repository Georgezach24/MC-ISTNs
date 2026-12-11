function p = handoverLstmPredict(M, seq, stat)
%HANDOVERLSTMPREDICT Πιθανότητα ping-pong από το LSTM του Model/train_handover_lstm.py.
%   seq:  W x F ακολουθία (παλαιότερο -> τρέχον βήμα), NaN = μη διαθέσιμη μέτρηση
%   stat: 1 x S στατικά χαρακτηριστικά τη στιγμή της απόφασης
%   Ίδια προεπεξεργασία με το Scaler της Python: τυποποίηση, NaN -> 0 και
%   δείκτης διαθεσιμότητας ανά χαρακτηριστικό. Πύλες με τη σειρά του PyTorch:
%   i, f, g, o (Hochreiter & Schmidhuber 1997).
s = (seq - M.SeqMu) ./ M.SeqSd;
avail = double(isfinite(s));
s(~isfinite(s)) = 0;
x = [s, avail];                    % W x 2F
z = (stat - M.StatMu) ./ M.StatSd;
z(~isfinite(z)) = 0;

H = M.Hidden;
h = zeros(H,1);
c = zeros(H,1);
b = M.Bih(:) + M.Bhh(:);
for t = 1:size(x,1)
    a  = M.Wih * x(t,:)' + M.Whh * h + b;
    ig = 1 ./ (1 + exp(-a(1:H)));
    fg = 1 ./ (1 + exp(-a(H+1:2*H)));
    gg = tanh(a(2*H+1:3*H));
    og = 1 ./ (1 + exp(-a(3*H+1:4*H)));
    c  = fg .* c + ig .* gg;
    h  = og .* tanh(c);
end
d = max(M.W1 * [h; z(:)] + M.B1(:), 0);
p = 1 / (1 + exp(-(M.W2 * d + M.B2)));
end
