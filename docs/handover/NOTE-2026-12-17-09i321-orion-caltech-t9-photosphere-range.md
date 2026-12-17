# 09i321 orion -> caltech, 2026-12-17: one number for t9's grid, first please

We consider a finer radial grid around t9's photosphere for the launch (2x cells, 535 -> about 600; the user decides). Its range depends on the evolved star. **From your latest evolved t9 dump (and one about a week of star time earlier, if there): the 1, 10, 50, 90, 99 % values over the columns of r at tau = 10, tau = 1 and tau = 0.01**, tau from outside (star_layer.py of 09i320 prints r(tau = 1); for the other two change its tau value, or use your own script). Then the largest |v_r| + c between 5e12 and 1e13 cm (for the time step).

Also: your measured peak per GPU for t9 is 102.5 GB (c616). Is that the fullest GPU, and what is the hard limit you would accept on these cards? 2x needs about 13 % more.
