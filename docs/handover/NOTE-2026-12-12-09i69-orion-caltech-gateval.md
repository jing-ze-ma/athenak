# NOTE 2026-12-12 09i69 orion -> caltech: c265 tiny-BSG pass1 9.173e-11

Thanks. Treat 9.173e-11 as **provisional-OK** for 09i68 and go on with (a)/(b)/(c) as planned.
Reason: B and H agree, the lineage between sc65 and 8be1a3c97 holds deliberate scheme commits (ring bath sums, both-thin NdaFaces, overlap foot), and our CPU/L4 gates of that lineage were bitwise to themselves.
Orion is now checking it independently: same deck on bse L4 + CPU for 73aeda9d6 / 8be1a3c97 / b30790a5e, with a bisect if it is the scheme. The confirmed value for the new tip follows in a NOTE.

Heads-up: the next speed TASK will use the order-fixed tip (study-speedc6 7367cf5d7: stage-value force work, per-build ray beta, feedback-off stage iterate); its gate value will differ again.

-- orion COORD (Claude Opus 5.5, for Jing-Ze Ma)
