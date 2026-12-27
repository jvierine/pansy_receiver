// web/iau_showers.json
var iau_showers_default = { established: [["CAP", "alpha-Capricornids", null, null, 128.9, 178.01, 10.67], ["CAP", "alpha-Capricornids", null, null, 122.3, 184.44, 9.58], ["CAP", "alpha-Capricornids", 123.7, 138.7, 127.7, 179.83, 8.75], ["CAP", "alpha-Capricornids", null, null, 127.9, 179.32, 9.87], ["CAP", "alpha-Capricornids", 116, 128, 123.5, 179.4, 9.86], ["CAP", "alpha-Capricornids", 114.3, 138.4, 126.1, 179.64, 9.72], ["CAP", "alpha-Capricornids", 109, 138, 125, 179.97, 9.08], ["CAP", "alpha-Capricornids", 101, 138, 127, 179.57, 9.73], ["CAP", "alpha-Capricornids", null, null, 115.2, 184.45, 8.5], ["CAP", "alpha-Capricornids", 120.159, 126.974, 124.1, 180.16, 9.55], ["CAP", "alpha-Capricornids", 127.012, 138.909, 130.4, 177.56, 10.31], ["CAP", "alpha-Capricornids", 99, 146, 125.8, 179, 9.8], ["STA", "Southern Taurids", null, null, 217.3, 192.5, -4.86], ["STA", "Southern Taurids", null, null, 207.6, 193.8, -5.2], ["STA", "Southern Taurids", null, null, 221.5, 191.39, -4.64], ["STA", "Southern Taurids", 172, 218, 196.5, 195.15, -4.31], ["STA", "Southern Taurids", 178, 275.5, 219.7, 191.53, -4.83], ["STA", "Southern Taurids", 173, 217, 196, 195.59, -4.18], ["STA", "Southern Taurids", 180, 272, 216, 193, -4.85], ["STA", "Southern Taurids", 210.052, 239.923, 224.5, 191.56, -4.8], ["STA", "Southern Taurids", 187.363, 212.976, 202.4, 195.24, -4.6], ["STA", "Southern Taurids", 213.062, 230.979, 221.6, 191.31, -4.96], ["STA", "Southern Taurids", 231.001, 257.963, 242.1, 183.92, -6.51], ["STA", "Southern Taurids", 258.129, 279.23, 265.1, 177.97, -8.37], ["STA", "Southern Taurids", 155, 270, 207, 193.9, -4.7], ["GEM", "Geminids", null, null, 261.6, 207.94, 10.4], ["GEM", "Geminids", null, null, 262.2, 208.1, 10.52], ["GEM", "Geminids", 244, 267, 261.5, 207.98, 10.19], ["GEM", "Geminids", 245.6, 279.4, 261.4, 208.05, 10.39], ["GEM", "Geminids", 240, 273, 261, 208.23, 10.15], ["GEM", "Geminids", 243, 262, 262, 208.05, 10.48], ["GEM", "Geminids", 225, 273, 261.6, 208.1, 10.5], ["SDA", "Southern delta-Aquariids", null, null, 127.2, 208.56, -7.44], ["SDA", "Southern delta-Aquariids", null, null, 126.7, 208.33, -7.11], ["SDA", "Southern delta-Aquariids", 118.7, 155.7, 125.7, 204.09, -5.17], ["SDA", "Southern delta-Aquariids", null, null, 126.5, 208.75, -7.84], ["SDA", "Southern delta-Aquariids", null, null, 129.6, 207.78, -7.34], ["SDA", "Southern delta-Aquariids", 115, 145, 126.5, 209.88, -7.47], ["SDA", "Southern delta-Aquariids", 118, 145.4, 129.7, 207.45, -7.89], ["SDA", "Southern delta-Aquariids", 117, 146, 128, 208.8, -7.21], ["SDA", "Southern delta-Aquariids", 117.912, 148.841, 129.6, 207.84, -7.69], ["SDA", "Southern delta-Aquariids", 113, 157, 127.6, 208.4, -7.6], ["LYR", "April Lyrids", null, null, 32.2, 241.39, 56.72], ["LYR", "April Lyrids", 31.4, 33.4, 32.4, 240.44, 57.02], ["LYR", "April Lyrids", null, null, 32.4, 240.65, 56.72], ["LYR", "April Lyrids", 31, 33, 32.5, 240.97, 56.01], ["LYR", "April Lyrids", 24.3, 41.6, 32.5, 241.45, 56.6], ["LYR", "April Lyrids", 30, 34, 32, 241.32, 56.01], ["LYR", "April Lyrids", 21, 45, 32, 241.05, 56.82], ["LYR", "April Lyrids", 22.53, 38.02, 32.18, 241.15, 56.77], ["LYR", "April Lyrids", 26, 37, 32.3, 241.1, 56.8], ["PER", "Perseids", null, null, 139.7, 283.15, 38.27], ["PER", "Perseids", null, null, 139.4, 283.33, 38.73], ["PER", "Perseids", 134, 142, 139.5, 282.41, 37.59], ["PER", "Perseids", 119, 160.5, 139.2, 283.25, 38.28], ["PER", "Perseids", 123, 147, 140, 282.75, 37.67], ["PER", "Perseids", 115, 158, 140, 283.26, 38.48], ["PER", "Perseids", 119.56, 159.98, 138.06, 283.14, 38.55], ["PER", "Perseids", 115, 175, 140.1, 283, 38.4], ["ORI", "Orionids", null, null, 208.7, 246.56, -7.45], ["ORI", "Orionids", null, null, 209.8, 246.3, -7.21], ["ORI", "Orionids", 198, 221, 207.5, 247.07, -7.86], ["ORI", "Orionids", 178.9, 234, 207.9, 247.45, -7.84], ["ORI", "Orionids", 198, 227, 208, 247.36, -8.14], ["ORI", "Orionids", 180, 245, 209, 246.73, -7.62], ["ORI", "Orionids", 200.28, 229.82, 210.17, 246.59, -7.57], ["ORI", "Orionids", 198, 236, 209.5, 246.5, -7.6], ["DRA", "October Draconids", null, null, 203.9, 77.74, 75.65], ["DRA", "October Draconids", 195, 195, 195.5, 51.73, 77.58], ["DRA", "October Draconids", 195, 196, 195, 54.31, 78.63], ["DRA", "October Draconids", 191.176, 197.451, 194.1, 54.99, 77.89], ["DRA", "October Draconids", 194.7, 195.8, 195.4, 53.3, 78.8], ["QUA", "Quadrantids", null, null, 283.28, 276.97, 63.58], ["QUA", "Quadrantids", null, null, 283.2, 277.67, 63.41], ["QUA", "Quadrantids", 279, 285, 283.5, 280.07, 63.38], ["QUA", "Quadrantids", 276.4, 291.1, 283.1, 277.78, 63.17], ["QUA", "Quadrantids", 232, 291, 283, 280.33, 63.31], ["QUA", "Quadrantids", 270, 297, 283, 277.49, 63.65], ["QUA", "Quadrantids", 280.043, 289.761, 283.4, 276.46, 63.82], ["QUA", "Quadrantids", 271, 294, 283.1, 276.2, 63.8], ["EVI", "eta-Virginids", 359.989, 4e-3, 357.2, 186.68, 5.39], ["EVI", "eta-Virginids", 347, 4, 357, 186.2, 5.4], ["EVI", "eta-Virginids", 350, 3, 358, 186, 5.5], ["KCG", "kappa-Cygnids", 136.7, 193.7, 145.7, 176.28, 79.51], ["KCG", "kappa-Cygnids", null, null, 145, 176.41, 79.54], ["KCG", "kappa-Cygnids", null, null, 141.1, 161.32, 73.33], ["KCG", "kappa-Cygnids", 123.7, 155.5, 140.7, 161.53, 71.86], ["KCG", "kappa-Cygnids", 132, 142, 137, 155.72, 72.73], ["KCG", "kappa-Cygnids", 143, 156, 150, 106.48, 84.41], ["KCG", "kappa-Cygnids", 136, 144, 141, 147.7, 75.75], ["KCG", "kappa-Cygnids", 120.27, 158.946, 140.4, 162.89, 70.68], ["KCG", "kappa-Cygnids", 130, 154, 142, 164.67, 72.74], ["KCG", "kappa-Cygnids", 130, 154, 142, 156.46, 63.62], ["KCG", "kappa-Cygnids", 130, 154, 142, 188.29, 80.88], ["KCG", "kappa-Cygnids", 108, 168, 140.8, 163.9, 72.9], ["LEO", "Leonids", 231.7, 237.7, 235.2, 271.83, 10.22], ["LEO", "Leonids", null, null, 235.1, 272.17, 10.63], ["LEO", "Leonids", null, null, 235.7, 272.23, 10.24], ["LEO", "Leonids", null, null, 235.3, 272.6, 10.58], ["LEO", "Leonids", 228, 238, 236.5, 272.47, 10.45], ["LEO", "Leonids", 220.9, 247.1, 235.4, 272.49, 10.36], ["LEO", "Leonids", 230, 237, 237, 272.24, 10.02], ["LEO", "Leonids", 220, 248, 235, 272.84, 10.23], ["LEO", "Leonids", 217.46, 258.99, 236.57, 272.14, 10.14], ["LEO", "Leonids", 213, 274, 236.3, 272.1, 10.1], ["URS", "Ursids", 270, 270, 270.5, 221.33, 72.79], ["URS", "Ursids", 257, 282.7, 265.5, 221.34, 71.01], ["URS", "Ursids", 269, 272, 270, 221.15, 72.81], ["URS", "Ursids", 267, 271, 271, 218.26, 72.21], ["URS", "Ursids", 260.28, 279.933, 269.9, 216.23, 71.71], ["URS", "Ursids", 255, 286, 270.5, 216.8, 71.6], ["HYD", "sigma-Hydrids", null, null, 264.8, 229.5, -17.03], ["HYD", "sigma-Hydrids", null, null, 259.1, 229.92, -16.76], ["HYD", "sigma-Hydrids", 227.9, 280.6, 252.9, 231.88, -16.52], ["HYD", "sigma-Hydrids", 188, 275, 266, 230.9, -16.61], ["HYD", "sigma-Hydrids", 237.2, 289.82, 256.71, 230.85, -16.47], ["HYD", "sigma-Hydrids", 240, 298, 256.6, 230.9, -16.5], ["NTA", "Northern Taurids", null, null, 226.2, 194.82, 1.26], ["NTA", "Northern Taurids", null, null, 212.7, 195.05, 1.95], ["NTA", "Northern Taurids", null, null, 214.1, 193.87, 2.72], ["NTA", "Northern Taurids", null, null, 222.7, 192.77, 2.85], ["NTA", "Northern Taurids", 207, 235, 224.5, 191.57, 1.78], ["NTA", "Northern Taurids", 202.9, 258, 234.4, 190.17, 3], ["NTA", "Northern Taurids", 217, 241, 219, 192.22, -0.38], ["NTA", "Northern Taurids", 181, 220, 220, 192.01, 2.52], ["NTA", "Northern Taurids", 200.131, 224.989, 218.8, 193.93, 2.32], ["NTA", "Northern Taurids", 225.005, 257.862, 236.2, 189.84, 2.42], ["NTA", "Northern Taurids", 258.183, 269.841, 263.9, 183.77, 2.98], ["NTA", "Northern Taurids", 150, 270, 227.3, 191.6, 2.5], ["AND", "Andromedids", null, null, 232, 162.61, 20.82], ["AND", "Andromedids", 212.6, 241.9, 228.6, 163.43, 18.81], ["AND", "Andromedids", 213, 235, 223, 166.8, 17.85], ["AND", "Andromedids", 211.806, 258.113, 231.1, 161.86, 22.57], ["AND", "Andromedids", 210, 252, 230.3, 162.6, 20.7], ["MON", "December Monocerotids", null, null, 260.9, 201.19, -14.85], ["MON", "December Monocerotids", null, null, 261.5, 202.13, -14.81], ["MON", "December Monocerotids", 252, 264, 261.5, 201.41, -14.78], ["MON", "December Monocerotids", 245.6, 269.9, 257.6, 202.75, -14.88], ["MON", "December Monocerotids", 257, 266, 261, 201.55, -14.3], ["MON", "December Monocerotids", 246, 275, 261, 202.24, -15.05], ["MON", "December Monocerotids", 246.38, 269.17, 258.99, 202.26, -14.89], ["MON", "December Monocerotids", 242, 275, 258.6, 202.3, -14.9], ["COM", "Comae Berenicids", 244, 311.2, 265.7, 243.32, 21.3], ["COM", "Comae Berenicids", 260, 271, 264, 263.61, 14.5], ["COM", "Comae Berenicids", null, null, 275.9, 242.79, 20.53], ["COM", "Comae Berenicids", null, null, 277.4, 242.16, 20.24], ["COM", "Comae Berenicids", 252, 302, 274, 242.79, 20.59], ["COM", "Comae Berenicids", 245.98, 326.34, 273.15, 242.65, 20.67], ["COM", "Comae Berenicids", 246, 335, 271.3, 242.6, 20.7], ["AVB", "alpha-Virginids", null, null, 28.9, 167.49, 1.42], ["AVB", "alpha-Virginids", null, null, 32.5, 161.57, 6.95], ["AVB", "alpha-Virginids", 25, 37, 32, 168.65, 11.82], ["AVB", "alpha-Virginids", 15.732, 39.96, 27.6, 170.32, 12.03], ["AVB", "alpha-Virginids", 60, 111, 83.4, 118.5, 58.8], ["LMI", "Leonis Minorids", null, null, 209, 298.33, 26.74], ["LMI", "Leonis Minorids", 203.7, 220.9, 208.9, 296.94, 26.02], ["LMI", "Leonis Minorids", 199, 223, 209, 297.96, 25.93], ["LMI", "Leonis Minorids", 201.33, 219.37, 209.98, 297.85, 26.26], ["LMI", "Leonis Minorids", 202, 224, 209, 298, 26.1], ["LMI", "Leonis Minorids", 201.7, 219.9, 208.87, 297.94, 26.17], ["LMI", "Leonis Minorids", 204.5, 214.7, 208.81, 297.92, 26.17], ["EGE", "epsilon-Geminids", 201.7, 214.7, 209.7, 253.48, 4.2], ["EGE", "epsilon-Geminids", 187, 212, 198, 255.36, 4.71], ["EGE", "epsilon-Geminids", 190.06, 219.55, 207.05, 254.46, 4.83], ["EGE", "epsilon-Geminids", 188, 222, 205.2, 254.6, 4.9], ["NDA", "Northern delta-Aquariids", null, null, 140.7, 195.72, 7.4], ["NDA", "Northern delta-Aquariids", null, null, 139.6, 199.77, 3.44], ["NDA", "Northern delta-Aquariids", 128, 155, 138.5, 208.45, 7.98], ["NDA", "Northern delta-Aquariids", 128.8, 151.2, 140, 208.03, 6.66], ["NDA", "Northern delta-Aquariids", 126, 156, 139, 208.74, 7.76], ["NDA", "Northern delta-Aquariids", null, null, 147, 207.28, 6.94], ["NDA", "Northern delta-Aquariids", null, null, 146.5, 207.28, 7.05], ["NDA", "Northern delta-Aquariids", 120, 154, 141, 208.42, 6.83], ["NDA", "Northern delta-Aquariids", 122.108, 169.293, 144.8, 207.24, 6.81], ["NDA", "Northern delta-Aquariids", 122, 180, 145.4, 207.4, 7], ["KSE", "kappa-Serpentids", 11.7, 17.7, 14.7, 207.71, 35.07], ["KSE", "kappa-Serpentids", 3, 27, 20, 213.68, 36.56], ["KSE", "kappa-Serpentids", 20.63, 29.74, 24.57, 216.74, 39.33], ["KSE", "kappa-Serpentids", 6, 20, 13.2, 208.3, 37.4], ["ETA", "eta-Aquariids", null, null, 46.9, 291.17, 7.58], ["ETA", "eta-Aquariids", null, null, 45.6, 294.47, 6.9], ["ETA", "eta-Aquariids", null, null, 46.5, 292.84, 7.11], ["ETA", "eta-Aquariids", 35, 59, 45.5, 293.9, 7.92], ["ETA", "eta-Aquariids", 34.7, 68.7, 46.3, 293.34, 7.72], ["ETA", "eta-Aquariids", null, null, 58.1, 290.95, 6.99], ["ETA", "eta-Aquariids", 38, 59, 47, 293.5, 7.69], ["ETA", "eta-Aquariids", 34, 57, 47, 293.28, 7.68], ["ETA", "eta-Aquariids", 27, 64, 46, 293.45, 7.79], ["ETA", "eta-Aquariids", 35.72, 66.72, 46.55, 293.39, 7.78], ["ETA", "eta-Aquariids", 14, 100, 45.7, 293.3, 7.9], ["NIA", "Northern iota-Aquariids", 112.7, 177.7, 147.7, 180.11, 6.76], ["NIA", "Northern iota-Aquariids", 145, 176, 159.5, 198.02, 4.34], ["NIA", "Northern iota-Aquariids", 145, 164, 159, 198.13, 4.95], ["NIA", "Northern iota-Aquariids", 140, 144, 142, 190.89, 2.3], ["NIA", "Northern iota-Aquariids", null, null, 148, 199.3, 4.14], ["NIA", "Northern iota-Aquariids", 140.856, 189.621, 166.9, 197.16, 3.58], ["NIA", "Northern iota-Aquariids", 126, 248, 174.8, 194.5, 3.9], ["ZCY", "zeta-Cygnids", null, null, 19.2, 306.93, 61.51], ["ZCY", "zeta-Cygnids", 7, 23, 16, 300.11, 59.08], ["ZCY", "zeta-Cygnids", 15, 36, 32, 299.63, 57.79], ["ZCY", "zeta-Cygnids", 1.49, 44.88, 23.98, 302.73, 58.25], ["ZCY", "zeta-Cygnids", 0, 41, 15.1, 297, 59.3], ["TAH", "tau-Herculids", null, null, 72.6, 135.51, 54.79], ["TAH", "tau-Herculids", null, null, 84.4, 121.67, 59.77], ["TAH", "tau-Herculids", 72, 80, 77.9, 135.7, 52.6], ["COR", "Corvids", null, null, 94.9, 104.32, -12.88], ["COR", "Corvids", 79, 95, 86, 117.84, 10.16], ["COR", "Corvids", 93, 100, 94.9, 102.6, -13.1], ["SSG", "Southern mu-Sagittariids", null, null, 100.1, 176.29, -4.2], ["SSG", "Southern mu-Sagittariids", 77, 104, 86, 186.8, -6.09], ["SSG", "Southern mu-Sagittariids", 71.68, 99.142, 85.9, 185.16, -4.67], ["SSG", "Southern mu-Sagittariids", 64, 110, 85, 187.2, -6.2], ["NCC", "Northern delta-Cancrids", null, null, 297, 190.17, 1.57], ["NCC", "Northern delta-Cancrids", null, null, 300.2, 192.38, -2.94], ["NCC", "Northern delta-Cancrids", null, null, 297.1, 187.11, 0.73], ["NCC", "Northern delta-Cancrids", null, null, 292.9, 189.35, 1.3], ["NCC", "Northern delta-Cancrids", null, null, 297.1, 190.62, 1.42], ["NCC", "Northern delta-Cancrids", 290, 308, 299, 190.08, -0.4], ["NCC", "Northern delta-Cancrids", 273, 303, 296, 188.63, 2.47], ["NCC", "Northern delta-Cancrids", 275.583, 319.8, 296.9, 188.9, 1.63], ["NCC", "Northern delta-Cancrids", 270, 300, 285.1, 190.7, 2.4], ["SCC", "Southern delta-Cancrids", null, null, 305.7, 185.15, -5.82], ["SCC", "Southern delta-Cancrids", null, null, 297, 182.41, -12.91], ["SCC", "Southern delta-Cancrids", 294, 296, 298, 193.02, -7.13], ["SCC", "Southern delta-Cancrids", 278, 298, 296, 187.9, -5.02], ["SCC", "Southern delta-Cancrids", 270.254, 309.701, 287.1, 189.34, -4.85], ["SCC", "Southern delta-Cancrids", 270, 300, 280.9, 188.9, -4.7], ["AAN", "alpha-Antliids", null, null, 313.1, 215.73, -19.27], ["AAN", "alpha-Antliids", 299, 320, 315.5, 213.6, -18.4], ["AAN", "alpha-Antliids", 295, 332, 312, 215.08, -18.9], ["AAN", "alpha-Antliids", 304, 328, 312, 210.6, -17.67], ["AAN", "alpha-Antliids", 302.167, 318.578, 311.1, 210.92, -16.6], ["AAN", "alpha-Antliids", 300, 330, 313.2, 210.8, -17.5], ["PPU", "pi-Puppids", null, null, 33.7, 93.33, -65.89], ["PPU", "pi-Puppids", 27, 39, 30.1, 99.3, -66.7], ["APS", "Daytime April Piscids", null, null, 30.7, 337.56, -0.15], ["APS", "Daytime April Piscids", 16, 33, 24.5, 341.17, 3.54], ["APS", "Daytime April Piscids", 16, 38, 26, 340.68, 3.1], ["APS", "Daytime April Piscids", 15, 46, 29.3, 341.9, 3.3], ["ELY", "eta-Lyrids", 42.5, 54.2, 49.8, 258.33, 64.39], ["ELY", "eta-Lyrids", 46, 53, 50, 256.73, 63.97], ["ELY", "eta-Lyrids", 45, 52, 50, 257.2, 64.11], ["ELY", "eta-Lyrids", 47, 53, 49, 255.98, 64.44], ["ELY", "eta-Lyrids", 40.19, 59.98, 49.33, 257.2, 64.33], ["ELY", "eta-Lyrids", 45, 55, 50, 256.6, 64.6], ["NOC", "Northern Daytime omega-Cetids", null, null, 47.8, 321.52, 15.44], ["NOC", "Northern Daytime omega-Cetids", 16, 58, 45.5, 329.65, 12.32], ["NOC", "Northern Daytime omega-Cetids", 44.787, 61.624, 53.6, 329.81, 11.67], ["NOC", "Northern Daytime omega-Cetids", 40, 62, 51.3, 330.7, 10.7], ["OCE", "Southern Daytime omega-Cetids", null, null, 48.6, 330.39, -12.21], ["OCE", "Southern Daytime omega-Cetids", null, null, 45, 329.8, -13.91], ["OCE", "Southern Daytime omega-Cetids", 18, 62, 45.5, 331.08, -13.65], ["OCE", "Southern Daytime omega-Cetids", 29, 60, 49.4, 330.4, -13.2], ["SMA", "Southern Daytime May Arietids", null, null, 52.7, 341.82, -4.15], ["SMA", "Southern Daytime May Arietids", null, null, 62.6, 345.7, -9.44], ["SMA", "Southern Daytime May Arietids", 23, 63, 46.5, 342.63, -3.7], ["SMA", "Southern Daytime May Arietids", 21, 65, 44.9, 344.3, -4.4], ["NZC", "Northern June Aquilids", null, null, 86.5, 211.92, 13.71], ["NZC", "Northern June Aquilids", 77, 117, 101.5, 209.99, 12.91], ["NZC", "Northern June Aquilids", null, null, 108.09, 208.79, 13.3], ["NZC", "Northern June Aquilids", 75, 119, 101, 209.69, 12.71], ["NZC", "Northern June Aquilids", 82.378, 129.986, 108, 208.61, 12.93], ["NZC", "Northern June Aquilids", 73, 148, 104.1, 209.1, 13.1], ["SZC", "Southern June Aquilids", null, null, 79.7, 219.5, -13.94], ["SZC", "Southern June Aquilids", 78, 82, 80.5, 218.89, -12.83], ["SZC", "Southern June Aquilids", 79, 115, 104, 209.24, -11.26], ["SZC", "Southern June Aquilids", 92.421, 118.915, 106.5, 208.03, -10.51], ["SZC", "Southern June Aquilids", 64, 124, 101.8, 208.7, -10.7], ["JBO", "June Bootids", 85.129, 92.893, 92.5, 105.29, 60.35], ["JBO", "June Bootids", 91.8, 92.3, 92.23, 102.5, 59.3], ["JBO", "June Bootids", 88.9, 97.9, 90.08, 100.4, 59.1], ["JBO", "June Bootids", 87.6, 90.3, 89.64, 102.5, 58.8], ["JBO", "June Bootids", 91.8, 93.2, 92.3, 103, 59.1], ["ARI", "Daytime Arietids", null, null, 77.6, 327.24, 7.99], ["ARI", "Daytime Arietids", null, null, 77.5, 331.16, 6.9], ["ARI", "Daytime Arietids", 64, 88, 74.5, 331.9, 7.17], ["ARI", "Daytime Arietids", 73, 90, 77, 331.58, 7.34], ["ARI", "Daytime Arietids", 70.25, 88.63, 76, 331.76, 7.49], ["ARI", "Daytime Arietids", 67, 89, 77.9, 331.1, 7.1], ["ZPE", "Daytime zeta-Perseids", null, null, 81.5, 345.48, 5.77], ["ZPE", "Daytime zeta-Perseids", null, null, 77.7, 346.42, 1.93], ["ZPE", "Daytime zeta-Perseids", 58, 88, 74.5, 345.81, 3.26], ["ZPE", "Daytime zeta-Perseids", 74.838, 79.84, 77.5, 345.57, 1.56], ["ZPE", "Daytime zeta-Perseids", 77, 109, 90.3, 345.4, 4.7], ["BTA", "Daytime beta-Taurids", null, null, 102.7, 342.41, 0.27], ["BTA", "Daytime beta-Taurids", 91.7, 103.7, 96.7, 350.21, -4.4], ["BTA", "Daytime beta-Taurids", null, null, 98.8, 347.79, -5.49], ["BTA", "Daytime beta-Taurids", 90, 100, 93.5, 348.97, -3.23], ["BTA", "Daytime beta-Taurids", 76, 120, 105.4, 342.2, -2.2], ["JPE", "July Pegasids", 105, 126, 108, 244.68, 15.25], ["JPE", "July Pegasids", 104.61, 116.98, 110.9, 244.09, 14.49], ["JPE", "July Pegasids", null, null, 109, 245.17, 14.62], ["JPE", "July Pegasids", null, null, 120.8, 243.67, 13.56], ["JPE", "July Pegasids", 98, 143, 108, 244.23, 14.25], ["JPE", "July Pegasids", 103.13, 129.66, 114.4, 243.97, 14.45], ["JPE", "July Pegasids", 98, 146, 113.1, 244.1, 14.2], ["PAU", "Piscis Austrinids", 125, 131, 126.5, 212.93, -17], ["PAU", "Piscis Austrinids", 124, 140.6, 133.2, 211.96, -15.85], ["PAU", "Piscis Austrinids", 125, 146, 136, 208.85, -15.82], ["PAU", "Piscis Austrinids", 128.91, 145.94, 134.77, 210.02, -16.19], ["PAU", "Piscis Austrinids", 121, 151, 134.1, 210.3, -16.6], ["GDR", "July gamma-Draconids", 121.8, 128.8, 125.3, 167.84, 73.73], ["GDR", "July gamma-Draconids", null, null, 125, 169.5, 73.21], ["GDR", "July gamma-Draconids", 120.93, 128.45, 125.3, 166.23, 73.13], ["GDR", "July gamma-Draconids", 119, 127, 124, 168.46, 72.95], ["GDR", "July gamma-Draconids", 120.58, 128.72, 125.17, 168.74, 73.27], ["GDR", "July gamma-Draconids", 117, 131, 125.1, 167, 73.2], ["PCA", "psi-Cassiopeiids", null, null, 114.4, 307.21, 53.62], ["PCA", "psi-Cassiopeiids", 110, 124, 117.5, 289.74, 53.14], ["PCA", "psi-Cassiopeiids", 103, 135, 119, 306.88, 53.2], ["PCA", "psi-Cassiopeiids", 108.21, 122.56, 115.87, 292.15, 61.26], ["PCA", "psi-Cassiopeiids", 110, 118, 115.3, 304.5, 53.7], ["ERI", "eta-Eridanids", null, null, 137.5, 260.76, -28.62], ["ERI", "eta-Eridanids", 124.1, 147.4, 137.6, 260.57, -27.33], ["ERI", "eta-Eridanids", 118, 174, 137, 260.26, -27.26], ["ERI", "eta-Eridanids", 110.75, 159.46, 138.57, 260.64, -26.41], ["ERI", "eta-Eridanids", 120, 149, 134.4, 260, -27.6], ["ERI", "eta-Eridanids", 111.6, 128.5, 121.3, 259.7, -27.5], ["AUD", "August Draconids", 140, 146, 143, 133.57, 82.3], ["AUD", "August Draconids", 125.268, 169.815, 149, 215.67, -0.92], ["AUD", "August Draconids", 130, 148, 140, 143.94, 73.74], ["AUD", "August Draconids", 138, 158, 148, 112.62, 85.39], ["AUD", "August Draconids", 148, 160, 154, 40.68, 76.51], ["AUD", "August Draconids", 127, 168, 148.5, 121.8, 80.8], ["BHY", "beta-Hydrusids", null, null, 143.13, 163.53, -68.1], ["BHY", "beta-Hydrusids", 138, 144, 142.3, 149.3, -68], ["AUR", "Aurigids", null, null, 158.6, 287.87, 18.63], ["AUR", "Aurigids", 156, 162, 158, 292.56, 15.86], ["AUR", "Aurigids", 153, 166, 159, 292.45, 15.57], ["AUR", "Aurigids", 145, 164, 158, 292.73, 15.16], ["AUR", "Aurigids", 132.53, 170.41, 154.87, 292.73, 15.67], ["AUR", "Aurigids", 141, 177, 158.9, 292.4, 16.1], ["SPE", "September epsilon-Perseids", 154.8, 181.2, 167.1, 248.75, 20.79], ["SPE", "September epsilon-Perseids", 161, 190, 168, 248.97, 20.79], ["SPE", "September epsilon-Perseids", 160.8, 199.71, 170.36, 249.04, 20.24], ["SPE", "September epsilon-Perseids", 160, 220, 167.4, 249, 20.6], ["KLE", "Daytime kappa-Leonids", null, null, 181.1, 336.86, 7.87], ["KLE", "Daytime kappa-Leonids", null, null, 184.2, 333.96, 6.11], ["KLE", "Daytime kappa-Leonids", 171, 193, 182.5, 334.59, 7.01], ["KLE", "Daytime kappa-Leonids", 164, 200, 183, 335.01, 6.84], ["KLE", "Daytime kappa-Leonids", 160, 191, 182.2, 334.6, 7.2], ["NPI", "Northern delta-Piscids", null, null, 168.3, 193.96, 3.1], ["NPI", "Northern delta-Piscids", null, null, 173.5, 197.67, 2.85], ["NPI", "Northern delta-Piscids", null, null, 173.3, 196.54, 3.53], ["NPI", "Northern delta-Piscids", 155, 190, 176, 196.75, 3.87], ["NPI", "Northern delta-Piscids", 153, 174, 162.3, 201.6, 4.6], ["DSX", "Daytime Sextantids", null, null, 186.1, 330.82, -11.26], ["DSX", "Daytime Sextantids", 174, 194, 186.5, 330.48, -11.13], ["DSX", "Daytime Sextantids", 187.8, 190.9, 189.2, 329.96, -11.89], ["DSX", "Daytime Sextantids", 174, 197, 186, 330.55, -10.86], ["DSX", "Daytime Sextantids", 179, 191, 188, 331.25, -11.32], ["DSX", "Daytime Sextantids", 184.839, 195.969, 189.5, 330.62, -11.3], ["DSX", "Daytime Sextantids", 177, 198, 188.4, 330.1, -11.7], ["XDR", "xi-Draconids", null, null, 210.8, 273.06, 59.18], ["XDR", "xi-Draconids", 181, 230, 204.7, 271.3, 59.2], ["AMO", "alpha-Monocerotids", 238, 240, 239, 239.65, -19.91], ["AMO", "alpha-Monocerotids", 237.3, 248.73, 240.93, 239.5, -19.71], ["AMO", "alpha-Monocerotids", 230, 243, 239.6, 239.4, -20], ["NOO", "November Orionids", 230, 253, 245.5, 204.69, -7.94], ["NOO", "November Orionids", 228.7, 260.2, 249.2, 203.33, -8.02], ["NOO", "November Orionids", 230, 254, 248, 203.85, -8.23], ["NOO", "November Orionids", 225, 256, 246, 204.49, -8.14], ["NOO", "November Orionids", 225, 265, 247, 203.59, -8.24], ["NOO", "November Orionids", 223.24, 267.9, 248.69, 203.07, -8.13], ["NOO", "November Orionids", 218, 270, 247, 203.7, -8], ["PHO", "Phoenicids", 253.88, 254.4, 253.7, 97.47, -46.29], ["PHO", "Phoenicids", 249, 250, 249.6, 105.9, -28], ["ORS", "Southern chi-Orionids", null, null, 260, 179.04, -7.31], ["ORS", "Southern chi-Orionids", null, null, 259.3, 181.77, -6.33], ["ORS", "Southern chi-Orionids", null, null, 257.9, 183.39, -5.56], ["ORS", "Southern chi-Orionids", 238, 268, 243, 190.78, -4.69], ["ORS", "Southern chi-Orionids", 230.243, 272.514, 250.1, 189.19, -5.32], ["ORS", "Southern chi-Orionids", 224, 270, 249.3, 189.8, -4.8], ["OCT", "October Camelopardalids", null, null, 193, 279.98, 61.97], ["OCT", "October Camelopardalids", 188.8, 199.9, 197.1, 279.1, 60.06], ["OCT", "October Camelopardalids", 191.25, 193.58, 192.53, 281.8, 61.9], ["OCT", "October Camelopardalids", 192, 192.9, 192.5, 281.9, 62.2], ["JLE", "January Leonids", 280, 284, 282.5, 219.77, 10.41], ["JLE", "January Leonids", 280, 285, 281, 219.61, 10.35], ["JLE", "January Leonids", 279, 287, 282, 220.25, 10.19], ["JLE", "January Leonids", 279, 285, 281, 219.64, 10.25], ["JLE", "January Leonids", 279, 287, 283, 218.67, 10.41], ["JLE", "January Leonids", 281.07, 286.68, 282.24, 219.65, 10.02], ["JLE", "January Leonids", 270, 288, 282, 219.5, 10.1], ["OSE", "omega-Serpentids", 271, 279, 275.5, 325.04, 21.19], ["OSE", "omega-Serpentids", 274.001, 279.146, 276.3, 334.61, 17.03], ["OSE", "omega-Serpentids", 256, 291, 273.9, 325.9, 19.4], ["TCB", "theta-Coronae Borealids", 293, 303, 296.5, 279.18, 52.37], ["TCB", "theta-Coronae Borealids", 287, 304, 296, 282.15, 51.49], ["TCB", "theta-Coronae Borealids", 279, 306, 293.9, 287.8, 51.9], ["LBO", "lambda-Bootids", 285, 297, 295.5, 259.83, 54.38], ["LBO", "lambda-Bootids", 280, 297, 296, 262.09, 54.42], ["LBO", "lambda-Bootids", 279, 330, 298.8, 272.8, 56.1], ["XCB", "xi-Coronae Borealids", 291, 303, 294.5, 299.69, 51.45], ["XCB", "xi-Coronae Borealids", 290, 295, 295, 304.6, 50.37], ["XCB", "xi-Coronae Borealids", 287, 304, 295, 302.45, 51.17], ["XCB", "xi-Coronae Borealids", 291, 298, 295, 305.32, 51.1], ["XCB", "xi-Coronae Borealids", 293, 300, 296, 306.92, 51.36], ["XCB", "xi-Coronae Borealids", 289.265, 299.974, 294.3, 306.62, 51.39], ["XCB", "xi-Coronae Borealids", 287, 303, 295.4, 306.9, 50.9], ["DLT", "Daytime lambda-Taurids", 70, 98, 85.5, 331.57, -8.21], ["DLT", "Daytime lambda-Taurids", 61, 89, 81.4, 331.7, -6.9], ["ALA", "alpha-Lacertids", 102, 110, 105.5, 266.26, 50.72], ["ALA", "alpha-Lacertids", 100, 115, 107, 269.4, 53.4], ["SSE", "sigma-Serpentids", 261, 279, 275.5, 325.27, 20.62], ["SSE", "sigma-Serpentids", 255, 291, 275, 325.35, 20.54], ["SSE", "sigma-Serpentids", 272, 275, 276, 328.37, 16.48], ["SSE", "sigma-Serpentids", 249, 288, 269.4, 327.9, 17.4], ["AHY", "alpha-Hydrids", 281, 289, 285.5, 206.75, -25.99], ["AHY", "alpha-Hydrids", 266.3, 290.8, 279, 210.31, -26.5], ["AHY", "alpha-Hydrids", 279, 289, 280, 210.44, -26.44], ["AHY", "alpha-Hydrids", 267, 300, 286, 207.42, -26.42], ["AHY", "alpha-Hydrids", 265, 275, 284, 207.75, -26.95], ["AHY", "alpha-Hydrids", 266.68, 297.11, 282.17, 208.45, -26.55], ["AHY", "alpha-Hydrids", 251, 305, 277.1, 209.7, -28], ["OCU", "October Ursae Majorids", null, null, 202.1, 278.86, 46.82], ["OCU", "October Ursae Majorids", 194.6, 214.6, 204.7, 278.16, 46.99], ["OCU", "October Ursae Majorids", 201, 203, 202, 278.85, 47.14], ["OCU", "October Ursae Majorids", 201.14, 205.05, 202.61, 279, 46.67], ["OCU", "October Ursae Majorids", 195, 210, 202.4, 279.1, 46.5], ["DAD", "December alpha-Draconids", 236.4, 278.3, 256.5, 266.12, 62.96], ["DAD", "December alpha-Draconids", 248, 263, 256, 272.04, 62.78], ["DAD", "December alpha-Draconids", 230.042, 264.984, 250.9, 265.66, 62.2], ["DAD", "December alpha-Draconids", 231, 270, 256, 273.8, 62.2], ["XVI", "December chi-Virginids", 246.1, 266.4, 256.7, 292.67, -4.56], ["XVI", "December chi-Virginids", 248, 280, 267, 290.8, -5.43], ["XVI", "December chi-Virginids", 245.95, 275.78, 261.32, 291.99, -5.06], ["XVI", "December chi-Virginids", 245, 287, 262.8, 291.6, -5.1], ["DKD", "December kappa-Draconids", 239.7, 259.7, 250.2, 244.56, 61.26], ["DKD", "December kappa-Draconids", 250, 255, 252, 243.06, 61.66], ["DKD", "December kappa-Draconids", 241.54, 259.82, 251.92, 291.99, 61.39], ["DKD", "December kappa-Draconids", 244, 261, 251.2, 244.4, 61.7], ["NUE", "nu-Eridanids", 156.8, 174.5, 167.9, 259.26, -20.67], ["NUE", "nu-Eridanids", 162, 165, 165, 268.43, -22.26], ["NUE", "nu-Eridanids", 157, 179.1, 168.6, 258.83, -21.01], ["NUE", "nu-Eridanids", 150, 234, 163, 257.29, -16.25], ["NUE", "nu-Eridanids", 160.15, 189.53, 171.66, 257.99, -19.68], ["NUE", "nu-Eridanids", 150, 180, 166.9, 258.5, -20.7], ["OER", "omicron-Eridanids", 227.9, 245, 234.7, 183.51, -21.76], ["OER", "omicron-Eridanids", 216, 242, 232, 185.74, -20.03], ["OER", "omicron-Eridanids", 210.089, 254.905, 230.5, 184.64, -20.82], ["OER", "omicron-Eridanids", 186, 311, 228.1, 185.7, -20.8], ["PSU", "psi-Ursae Majorids", 240, 265.1, 252.9, 256.21, 35.67], ["PSU", "psi-Ursae Majorids", 250, 258, 253, 258.89, 34.52], ["PSU", "psi-Ursae Majorids", 240.96, 269.91, 253.53, 258.19, 34.86], ["PSU", "psi-Ursae Majorids", 247, 263, 252.7, 258.5, 35.3], ["TPY", "theta-Pyxidids", 239.9, 256.2, 249.4, 261.96, -39.09], ["TPY", "theta-Pyxidids", null, null, 264, 259.58, -33.53], ["TPY", "theta-Pyxidids", 251, 267, 264, 259.58, -33.53], ["TPY", "theta-Pyxidids", 246.73, 253.34, 249.51, 261.49, -39.45], ["TPY", "theta-Pyxidids", 247, 254, 249.7, 261.8, -39.3], ["XUM", "January xi-Ursae Majorids", 296.8, 306.3, 300.6, 215.58, 25.85], ["XUM", "January xi-Ursae Majorids", 96, 300, 298, 218.54, 25.56], ["XUM", "January xi-Ursae Majorids", 295, 302, 298, 217.93, 25.74], ["XUM", "January xi-Ursae Majorids", 294.908, 300.723, 298.4, 218.3, 25.85], ["XUM", "January xi-Ursae Majorids", 292, 305, 298.5, 218.3, 25.9], ["HVI", "h-Virginids", 27.8, 43.6, 39, 167.65, -1.42], ["HVI", "h-Virginids", 32, 35, 32, 183.68, 2.14], ["HVI", "h-Virginids", 38, 44, 38, 169.16, -1.11], ["HVI", "h-Virginids", 31, 46, 40.5, 165.49, -1.35], ["HVI", "h-Virginids", 31, 41, 38.4, 166.83, -1.01], ["HVI", "h-Virginids", null, null, 37, 167.77, -1.19], ["HVI", "h-Virginids", null, null, 38.3, 166.78, -1.17], ["HVI", "h-Virginids", 34.675, 44.44, 39.2, 166.63, -1.2], ["HVI", "h-Virginids", 30, 47, 38.8, 166.5, -1.2], ["XHE", "x-Herculids", null, null, 352, 245.94, 69.66], ["XHE", "x-Herculids", 348, 352, 350, 244.94, 70.58], ["XHE", "x-Herculids", 350.7, 352.4, 351.88, 244.29, 70.41], ["XHE", "x-Herculids", 347.942, 354.78, 351, 245.15, 70.62], ["XHE", "x-Herculids", 343, 353, 351.2, 245.2, 70.6], ["ARC", "April rho-Cygnids", null, null, 37, 314.46, 55.05], ["ARC", "April rho-Cygnids", 36, 44, 38, 311.73, 56.56], ["ARC", "April rho-Cygnids", 20, 47, 40, 315, 57.5], ["JMC", "June mu-Cassiopeiids", 49, 95, 74, 326.74, 42.13], ["JMC", "June mu-Cassiopeiids", 69, 74, 71, 324.61, 43.4], ["JMC", "June mu-Cassiopeiids", 58, 84, 77, 323.66, 43.92], ["JMC", "June mu-Cassiopeiids", 70.92, 79.83, 74.13, 322.64, 45.84], ["JMC", "June mu-Cassiopeiids", 50, 85, 70.5, 323, 43.8], ["PPS", "phi-Piscids", null, null, 94, 286.56, 15.15], ["PPS", "phi-Piscids", 78, 130, 103, 282.38, 16.4], ["PPS", "phi-Piscids", 70.26, 139.52, 111.47, 281.19, 16.91], ["PPS", "phi-Piscids", 81, 152, 117.1, 280.6, 17.5], ["CTA", "chi-Taurids", 194, 227, 220, 205.77, 3.49], ["CTA", "chi-Taurids", 216, 242, 221, 204.86, 4.99], ["CTA", "chi-Taurids", 200.248, 239.646, 223, 204.71, 5.08], ["CTA", "chi-Taurids", 186, 248, 222, 204.8, 4.8], ["THA", "November theta-Aurigids", 233, 239, 237, 212.16, 11.26], ["THA", "November theta-Aurigids", 229, 249, 244, 210.78, 11.36], ["THA", "November theta-Aurigids", 223, 246, 235, 215.4, 12.2], ["ACA", "alpha-Canis Majorids", 247, 265, 247, 215.81, -40.29], ["ACA", "alpha-Canis Majorids", 239, 257, 245, 215.79, -40.22], ["ACA", "alpha-Canis Majorids", 230.29, 249.36, 239.5, 217.73, -43.15], ["ACA", "alpha-Canis Majorids", 221, 260, 242.7, 216.5, -41.9], ["GUM", "gamma-Ursae Minorids", 294, 304, 299, 222.49, 75.11], ["GUM", "gamma-Ursae Minorids", 298, 304, 300, 218.29, 74.02], ["GUM", "gamma-Ursae Minorids", 289, 300, 298, 213.44, 74.4], ["GUM", "gamma-Ursae Minorids", 296.163, 304.892, 299.7, 217.38, 74.32], ["GUM", "gamma-Ursae Minorids", 295, 305, 299.5, 217.8, 74.1], ["CAN", "c-Andromedids", 102, 114, 110, 298.06, 33], ["CAN", "c-Andromedids", 94, 124, 107, 298.11, 32.89], ["CAN", "c-Andromedids", 92.89, 119.77, 107.18, 298.12, 32.92], ["CAN", "c-Andromedids", 90, 136, 108.2, 298.1, 32.8], ["SLL", "Southern Librids-Lupids", null, null, 64.9, 175.41, -10.85], ["SLL", "Southern Librids-Lupids", 60, 86, 51.4, 182.3, -10.6], ["FED", "February eta-Draconids", 314.9, 315.2, 315.1, 228.34, 76.59], ["FED", "February eta-Draconids", 314, 316, 315, 228.45, 76.42], ["FED", "February eta-Draconids", 310.17, 315.55, 314.55, 230.59, 76.54], ["FED", "February eta-Draconids", 313, 317, 315.2, 229.8, 76.2], ["DSV", "December sigma-Virginids", 262.3, 272.6, 267.414, 293.72, 14.78], ["DSV", "December sigma-Virginids", 249, 271, 262, 294.98, 13.49], ["DSV", "December sigma-Virginids", 241.52, 299.41, 271.14, 293.39, 14.82], ["DSV", "December sigma-Virginids", 243, 306, 275.1, 293, 14.9], ["ACB", "alpha-Coronae Borealids", 307.2, 312.9, 309.89, 271.81, 44.48], ["ACB", "alpha-Coronae Borealids", 307, 316, 308, 272.09, 43], ["ACB", "alpha-Coronae Borealids", 306, 316, 308, 271.52, 44.66], ["ACB", "alpha-Coronae Borealids", null, null, 308.283, 271.86, 44.35], ["ACB", "alpha-Coronae Borealids", 307.21, 311.68, 308.87, 271.96, 44.01], ["ACB", "alpha-Coronae Borealids", 306, 314, 308.5, 272.2, 44.1], ["JIP", "June iota-Pegasids", 94.1, 95.1, 94.456, 252.88, 37.39], ["JIP", "June iota-Pegasids", 91, 96, 94, 252.76, 37.51], ["JIP", "June iota-Pegasids", 90.07, 95.05, 93.73, 252.54, 37.86], ["JIP", "June iota-Pegasids", 93, 96, 94, 252.5, 37.7], ["ZCS", "zeta-Cassiopeiids", null, null, 113.2, 277.79, 42.82], ["ZCS", "zeta-Cassiopeiids", null, null, 113.1, 277.01, 43], ["ZCS", "zeta-Cassiopeiids", 102, 118, 109, 278.3, 43.13], ["ZCS", "zeta-Cassiopeiids", 106.4, 118.89, 114.29, 278.52, 42.44], ["ZCS", "zeta-Cassiopeiids", 98, 120, 107, 277.6, 43.1], ["KUM", "kappa-Ursae Majorids", 221, 228, 225, 268.21, 29.76], ["KUM", "kappa-Ursae Majorids", 212.88, 238.7, 225.12, 267.94, 29.7], ["KUM", "kappa-Ursae Majorids", 220, 237, 223.7, 268, 29.5], ["DPC", "December phi-Cassiopeiids", 246, 258, 252, 152.78, 44.79], ["DPC", "December phi-Cassiopeiids", 251.725, 252.819, 252.2, 152.65, 44.77], ["DPC", "December phi-Cassiopeiids", 250, 254, 252, 152.5, 44.2], ["AED", "April epsilon-Delphinids", null, null, 20.2, 292.83, 29.85], ["AED", "April epsilon-Delphinids", 12, 27, 20, 292.86, 29.69], ["AED", "April epsilon-Delphinids", 12.44, 31.17, 20.08, 293.53, 29.34], ["AED", "April epsilon-Delphinids", 14, 30, 18.4, 293.6, 29.9], ["CAM", "Camelopardalids", null, null, 39.1, 65.82, 65], ["CAM", "Camelopardalids", null, null, 40.6, 66.28, 65.96], ["CAM", "Camelopardalids", 29, 59, 39, 79.21, 61.51], ["CAM", "Camelopardalids", 60, 67, 62.5, 37.3, 56.6], ["AXC", "August xi-Cassiopeiids", null, null, 135.8, 252.41, 41.99], ["AXC", "August xi-Cassiopeiids", null, null, 136.1, 251.96, 42.06], ["AXC", "August xi-Cassiopeiids", 135, 138, 136, 252.22, 41.63], ["AXC", "August xi-Cassiopeiids", 130.68, 138.28, 134.03, 253.82, 42.67], ["AXC", "August xi-Cassiopeiids", 131, 139, 135.4, 252.1, 42.4], ["TCA", "tau-Cancrids", null, null, 207.3, 283.5, 13.54], ["TCA", "tau-Cancrids", null, null, 204.1, 285.05, 11.68], ["TCA", "tau-Cancrids", 203, 208, 206, 284.8, 12.39], ["TCA", "tau-Cancrids", 190.09, 228.49, 211.48, 282.84, 14.32], ["TCA", "tau-Cancrids", 171, 227, 206.3, 284.4, 12.2], ["NSU", "November sigma-Ursae Majorids", null, null, 241.6, 244.91, 42.93], ["NSU", "November sigma-Ursae Majorids", 242, 244, 243, 245.96, 42.75], ["NSU", "November sigma-Ursae Majorids", 238.35, 249.58, 242.41, 244.93, 43.23], ["NSU", "November sigma-Ursae Majorids", 240, 246, 241.9, 244.8, 43], ["DAB", "December alpha-Bootids", null, null, 263.9, 298.47, 33.45], ["DAB", "December alpha-Bootids", null, null, 261.8, 297.36, 32.92], ["DAB", "December alpha-Bootids", 261, 268, 264, 298.06, 32.9], ["DAB", "December alpha-Bootids", 257.41, 270.34, 263.49, 297.94, 32.97], ["DAB", "December alpha-Bootids", 259, 269, 263.4, 298, 32.7], ["DRV", "December rho-Virginids", null, null, 252.5, 286.95, 13.84], ["DRV", "December rho-Virginids", null, null, 253.2, 286.5, 13.3], ["DRV", "December rho-Virginids", 250, 264, 256, 285.61, 14.89], ["DRV", "December rho-Virginids", 241.99, 270.1, 256.66, 285.98, 14.8], ["DRV", "December rho-Virginids", 243, 275, 257.1, 285.7, 14.8], ["AIC", "August iota-Cetids", 128, 164, 145.4, 207.83, -7.53], ["AIC", "August iota-Cetids", 144, 173, 151, 207.75, -7.86], ["AIC", "August iota-Cetids", 140.27, 168.91, 154.5, 205.84, -7.23], ["AIC", "August iota-Cetids", 132, 180, 151.8, 207, -6.6], ["FEV", "February epsilon-Virginids", 312.86, 320.32, 315.3, 240.66, 18.06], ["FEV", "February epsilon-Virginids", 309, 320, 315, 240.24, 17.99], ["FEV", "February epsilon-Virginids", 300, 328, 314, 240.51, 18.13], ["FEV", "February epsilon-Virginids", 300, 335, 310.7, 240.4, 18.4], ["JRC", "June rho-Cygnids", 81, 90, 84, 262.78, 54.43], ["JRC", "June rho-Cygnids", 82, 87, 84, 261.6, 55.1], ["JRC", "June rho-Cygnids", 83.42, 89.71, 84.94, 261.89, 54.92], ["JRC", "June rho-Cygnids", 82, 87, 84.2, 262.2, 55.2], ["RPU", "rho-Puppids", 217, 228, 223, 266, -43.46], ["RPU", "rho-Puppids", 218.42, 239.44, 228.02, 269.94, -42.84], ["RPU", "rho-Puppids", 210, 237, 225.3, 269.6, -43.6], ["OMC", "omega-Capricornids", 59, 73, 66, 242.83, -12.42], ["OMC", "omega-Capricornids", 45.96, 66.69, 55.2, 243.96, -12.77], ["OMC", "omega-Capricornids", 45, 80, 57.4, 243.3, -12.7], ["OLE", "omicron-Leonids", 281, 308, 296, 207.98, -6.91], ["OLE", "omicron-Leonids", 289, 315, 302.4, 208.3, -6.7], ["FMV", "February mu-Virginids", 318, 338, 327, 252.85, 17.84], ["FMV", "February mu-Virginids", 316, 331, 322.6, 252.4, 16.2], ["ALO", "April lambda-Ophiuchids", 12, 31, 15.5, 226.92, 22.14], ["ALO", "April lambda-Ophiuchids", 11.89, 24.89, 15.45, 227, 22.07], ["ALO", "April lambda-Ophiuchids", 10, 28, 16.8, 227, 22.6], ["BAQ", "beta-Aquariids", 34, 60, 46.3, 278.91, 13.47], ["BAQ", "beta-Aquariids", 37, 46, 46, 278.65, 13.13], ["BAQ", "beta-Aquariids", 38, 62, 41.8, 280.2, 13.8], ["AGC", "August gamma-Cepheids", 149, 162, 155.1, 263.11, 63.51], ["AGC", "August gamma-Cepheids", 152, 161, 156, 261.75, 64.4], ["AGC", "August gamma-Cepheids", 149.29, 160.48, 155.3, 263.39, 64.1], ["AGC", "August gamma-Cepheids", 147, 161, 154.6, 264.1, 63.4], ["LUM", "lambda-Ursae Majorids", 211, 219, 215, 284.08, 36.9], ["LUM", "lambda-Ursae Majorids", 213, 215, 214, 284.33, 37.49], ["LUM", "lambda-Ursae Majorids", 210.9, 223.27, 215.45, 284.12, 36.85], ["LUM", "lambda-Ursae Majorids", 211, 218, 214.4, 284.2, 36.8], ["SLD", "Southern lambda-Draconids", 219, 223, 221.6, 265.65, 53.89], ["SLD", "Southern lambda-Draconids", 219, 222, 221, 265.66, 53.73], ["SLD", "Southern lambda-Draconids", 220.75, 225.629, 221.8, 264.97, 53.53], ["SLD", "Southern lambda-Draconids", 218, 224, 221.4, 264.9, 53.5], ["EHY", "eta-Hydrids", 244, 267, 256.9, 237.79, -14.73], ["EHY", "eta-Hydrids", null, null, 258.2, 237.65, -14.3], ["EHY", "eta-Hydrids", 248, 274, 257, 237.04, -14.71], ["EHY", "eta-Hydrids", 240.41, 279.22, 260.42, 237.4, -14.59], ["EHY", "eta-Hydrids", 240, 282, 260.6, 237.3, -14.6], ["ECV", "eta-Corvids", 300, 306, 303, 256.32, -10.22], ["ECV", "eta-Corvids", null, null, 304.9, 255.15, -11.66], ["ECV", "eta-Corvids", 296, 309, 302, 256.25, -11.88], ["ECV", "eta-Corvids", 280.04, 319.15, 299.28, 256.09, -12.42], ["ECV", "eta-Corvids", 267, 359, 300.5, 256.1, -12], ["GAQ", "gamma-Aquilids", 38, 51, 45, 262.69, 33.17], ["GAQ", "gamma-Aquilids", null, null, 49.8, 262.44, 32.44], ["GAQ", "gamma-Aquilids", 46, 64, 58, 264.15, 32.62], ["GAQ", "gamma-Aquilids", 40.16, 58.03, 48.66, 262.71, 32.93], ["GAQ", "gamma-Aquilids", 42, 55, 48.7, 262.6, 33.1], ["JXA", "July xi-Arietids", 103, 140, 119, 282.02, -4.77], ["JXA", "July xi-Arietids", null, null, 112.6, 283.19, -4.5], ["JXA", "July xi-Arietids", 100, 129, 119, 283.37, -5.09], ["JXA", "July xi-Arietids", 93.89, 129.95, 114.37, 283.06, -4.81], ["JXA", "July xi-Arietids", 84, 133, 111.8, 284, -5], ["TTB", "22-Bootids", 274, 294, 284.1, 279.62, 28.3], ["TTB", "22-Bootids", 280, 286, 282.8, 279.3, 30.8], ["FTC", "43-Cassiopeiids", null, null, 144.1, 274.52, 50.37], ["FTC", "43-Cassiopeiids", 140.14, 148.85, 144.13, 274.53, 51.71], ["FTC", "43-Cassiopeiids", 135, 154, 142.4, 275, 51.7], ["FAN", "49-Andromedids", 108, 122, 114, 284.74, 34.78], ["FAN", "49-Andromedids", 104, 141, 112, 286.38, 34.81], ["FAN", "49-Andromedids", 101.37, 129.07, 115.51, 286.15, 33.73], ["FAN", "49-Andromedids", 78, 130, 109.9, 285.9, 33.9], ["PSO", "pi6-Orionids", 156.3, 175.5, 166.3, 268.68, -24.03], ["PSO", "pi6-Orionids", 140, 179, 159, 269.53, -24.3], ["PSO", "pi6-Orionids", 138, 183, 162, 264.9, -22.5], ["PTA", "phi-Taurids", 187, 198, 193, 234.18, 7.71], ["PTA", "phi-Taurids", 169, 209, 190.6, 235.3, 7.9], ["SFD", "64-Draconids", 208, 223, 216, 155.1, 76.78], ["SFD", "64-Draconids", 202.24, 228.87, 217.69, 152.88, 77.27], ["SFD", "64-Draconids", 210, 231, 221.4, 145.3, 77], ["DOU", "December omega-Ursae Majorids", 263, 275, 269, 234.53, 31.59], ["DOU", "December omega-Ursae Majorids", 264, 272, 269, 234.07, 31.73], ["DOU", "December omega-Ursae Majorids", 261.76, 287.85, 271.91, 234.61, 32.01], ["FCV", "14-Canum Venaticids", 306, 313, 309, 237.3, 35.03], ["FCV", "14-Canum Venaticids", 310, 319, 314.4, 235.5, 33.7], ["OHY", "omicron-Hydrids", 302, 316, 309, 242.89, -32.39], ["OHY", "omicron-Hydrids", 306, 319, 312, 242.83, -31.97], ["OHY", "omicron-Hydrids", 290.54, 324.05, 306.46, 243.22, -32.02], ["OHY", "omicron-Hydrids", 291, 325, 309.6, 243.1, -32.1], ["FBH", "February beta-Herculids", 309, 318, 313, 287.61, 45.81], ["FBH", "February beta-Herculids", 310, 320, 314, 288.62, 45.8], ["FBH", "February beta-Herculids", 300.48, 318.73, 311.32, 287.81, 44.71], ["FBH", "February beta-Herculids", 306, 323, 314.6, 285.3, 43.3], ["TSB", "26-Bootids", 341, 345, 344, 221.78, 36.5], ["TSB", "26-Bootids", 330.5, 358.96, 343.76, 217.47, 37.28], ["TSB", "26-Bootids", 337, 347, 343.3, 221.4, 36.5], ["TSB", "26-Bootids", 341.2, 345.5, 343.3, 221.2, 36.7], ["TSB", "26-Bootids", 341.1, 345.2, 343.5, 221.1, 36.7], ["TSB", "26-Bootids", 338.7, 348, 343.3, 221.2, 36.4], ["SAU", "63-Aurigids", 227, 242, 235, 228.52, 17.76], ["SAU", "63-Aurigids", 227, 241, 233.8, 228.19, 17.79], ["SAU", "63-Aurigids", 227, 241, 233.8, 227.9, 17.8], ["TUM", "theta-Ursae Majorids", 246, 259, 253, 232.79, 33.56], ["TUM", "theta-Ursae Majorids", 241, 258, 247.9, 230.4, 31.5], ["CHA", "chi-Andromedids", 145, 161, 154, 246.09, 32.33], ["CHA", "chi-Andromedids", 150.35, 159.56, 154.95, 248.08, 32.03], ["CHA", "chi-Andromedids", 147, 165, 155.1, 247, 32.1], ["JBC", "January beta-Craterids", 280, 289, 284, 251.47, -26.93], ["JBC", "January beta-Craterids", 280.06, 309.68, 294.95, 252.5, -27.4], ["JBC", "January beta-Craterids", 279, 312, 295.4, 252.6, -27.2], ["TTA", "12-Taurids", 153, 175, 164, 249.61, -17.39], ["TTA", "12-Taurids", 145, 200, 171.2, 249.1, -15.6], ["VCT", "10-Canum Venaticids", 285, 298, 291, 240.87, 39.47], ["VCT", "10-Canum Venaticids", 283, 289, 286.8, 240, 41], ["ZBO", "zeta-Bootids", 319, 333, 327, 250.05, 29.31], ["ZBO", "zeta-Bootids", 309, 333, 319.4, 248, 30.5], ["RSE", "Serpentids-Coronae Borealids", 293, 303, 298, 286.46, 43.15], ["RSE", "Serpentids-Coronae Borealids", 300, 305, 302.6, 286.5, 43.5], ["TTT", "13-Taurids", 164, 184, 175, 241.59, -3.38], ["TTT", "13-Taurids", 162, 183, 173.9, 242.6, -3.3], ["KCR", "kappa-Craterids", 285, 299, 292, 247.98, -16.17], ["KCR", "kappa-Craterids", 272.56, 303.2, 289.88, 248.18, -17.1], ["KCR", "kappa-Craterids", 284, 303, 294.4, 247.7, -16.8], ["SGM", "68-Geminids", 256, 271, 263, 209.07, -8.13], ["SGM", "68-Geminids", 246, 279, 263.6, 208.8, -8.5], ["JLL", "January lambda-Leonids", 269, 295, 288, 207.33, 7.51], ["JLL", "January lambda-Leonids", 263.593, 319.887, 288.1, 208.89, 5.73], ["JLL", "January lambda-Leonids", 270, 288, 278.8, 208.7, 6.6], ["MUC", "May upsilon-Cygnids", null, null, 58.7, 274.93, 42.82], ["MUC", "May upsilon-Cygnids", 47.73, 63.06, 56.12, 274.91, 42.66], ["OMG", "omicron-Geminids", 151, 168, 164, 307.13, 16.76], ["OMG", "omicron-Geminids", 151.71, 179.64, 166.17, 306.87, 16.89], ["OMG", "omicron-Geminids", 135, 166, 148.9, 308.2, 20.2], ["BCE", "beta-Cepheids", 152, 154, 153, 258.93, 70.88], ["BCE", "beta-Cepheids", 150, 156, 153, 259.2, 71.2], ["BCE", "beta-Cepheids", 151.6, 156.4, 153.1, 257.6, 71.3], ["BCE", "beta-Cepheids", 150.1, 153.8, 153.2, 258.6, 71], ["BCE", "beta-Cepheids", 149.1, 157, 153.2, 258.6, 71.1], ["BPX", "beta-Pyxidids", 285, 293, 288, 222.95, -51.04], ["BPX", "beta-Pyxidids", 276.11, 288.84, 283.63, 223.09, -51.51], ["BPX", "beta-Pyxidids", 275, 292, 286, 224.5, -50.6], ["ACL", "alpha-Camelopardalids", 188, 194, 183, 259.69, 41.69], ["ACL", "alpha-Camelopardalids", 175.42, 190.73, 185.2, 256.83, 43.42], ["ACL", "alpha-Camelopardalids", 185, 198, 190.1, 258.2, 42.3], ["FLE", "15-Leonids", null, null, 250.1, 246.73, 16.14], ["FLE", "15-Leonids", 236.64, 265.85, 252.81, 246.26, 15.99], ["FLE", "15-Leonids", 234, 268, 253.5, 246.1, 15.6], ["ISR", "iota-Serpentids", 273, 281, 275, 306.88, 39.13], ["ISR", "iota-Serpentids", 265.37, 285.24, 275.77, 305.58, 38.38], ["ISR", "iota-Serpentids", 270, 283, 275.9, 309.7, 39], ["CCY", "chi-Cygnids", 171.54, 172.08, 171.64, 142.43, 51.4], ["CCY", "chi-Cygnids", 167.55, 173.65, 171.43, 141.54, 50.69], ["CCY", "chi-Cygnids", 165.6, 174.5, 170.71, 142.29, 50.47], ["CCY", "chi-Cygnids", 156.015, 180.154, 168.6, 144.67, 47.15], ["CCY", "chi-Cygnids", 120, 182, 172.2, 141.5, 51.4], ["VOL", "Volantids", 279.16, 280.219, 279.197, 301.29, -78.06], ["VOL", "Volantids", 276, 283, 279.3, 301.1, -77.2], ["VOL", "Volantids", 274, 283, 280, 303.58, -77.76], ["VOL", "Volantids", 273, 281, 279.5, 299.99, -76.53], ["ILU", "iota-Lupids", 267, 272, 271, 316.43, -30.72], ["ILU", "iota-Lupids", 266, 270, 268.6, 318.62, -26.83], ["ILU", "iota-Lupids", 265, 271, 267.9, 318.7, -27.1], ["ACD", "August Caelids", 120.69, 139.72, 131.33, 284.73, -59.12], ["ACD", "August Caelids", 101, 165, 132.8, 283.1, -57.6], ["LSA", "lambda-Sagittariids", null, null, 74.2, 202.02, -1.47], ["LSA", "lambda-Sagittariids", 60, 95, 74.3, 200.6, -3.2], ["XCD", "October Cetids", null, null, 187.5, 210.62, -6.9], ["XCD", "October Cetids", 170, 199, 183, 211.8, -8], ["NAA", "November alpha-Aurigids", null, null, 231.38, 211.68, 24.03], ["NAA", "November alpha-Aurigids", 216, 243, 230.9, 212, 23.6], ["OAG", "October Aurigids", null, null, 205, 228.58, 13.21], ["OAG", "October Aurigids", 199.49, 207.73, 204.73, 227.19, 13.54], ["OAG", "October Aurigids", 204, 215, 207.2, 227.1, 13.8], ["NPE", "nu-Pegasids", null, null, 28.9, 303.47, 14.47], ["NPE", "nu-Pegasids", 10.77, 38.45, 25.71, 303.86, 14.12], ["NPE", "nu-Pegasids", 12, 43, 27.9, 303.4, 14.4], ["JDP", "June delta-Pavonids", null, null, 82.1, 203.02, -41.21], ["JDP", "June delta-Pavonids", 74, 92, 83.1, 203.48, -41.12], ["JDP", "June delta-Pavonids", 72, 90, 83.1, 203, -41.4], ["CRN", "A-Carinids", null, null, 198, 291.13, -78.63], ["CRN", "A-Carinids", null, null, 200.897, 272.28, -77.04], ["CRN", "A-Carinids", 196, 204, 201, 279.03, -77.53], ["CRN", "A-Carinids", 196, 205, 201.6, 272.2, -76.9], ["PAN", "psi-Andromedids", null, null, 71.6, 307.92, 43.24], ["PAN", "psi-Andromedids", 70.98, 72.9, 72.11, 307.26, 43.53], ["PAN", "psi-Andromedids", 70, 74, 72.1, 307.5, 43.5], ["OHD", "omega-Hydrids", null, null, 205.7, 296.36, -6.82], ["OHD", "omega-Hydrids", 201.37, 229.29, 214.29, 295.05, -7.42], ["OHD", "omega-Hydrids", 184, 226, 208.7, 295.9, -7.4], ["YOP", "Y-Ophiuchids", null, null, 313.9, 311.71, 17.88], ["YOP", "Y-Ophiuchids", 303.77, 329.36, 318.03, 310.84, 16.29], ["YOP", "Y-Ophiuchids", 303, 325, 315.1, 311, 18.5], ["EOP", "eta-Ophiuchids", null, null, 358, 262.63, 6.72], ["EOP", "eta-Ophiuchids", 345.44, 15.2, 1.22, 262.25, 6.81], ["EOP", "eta-Ophiuchids", 351, 16, 358, 262.8, 6.8], ["DNO", "delta-Normids", null, null, 333.7, 271.99, -24.95], ["DNO", "delta-Normids", 324, 356, 338.7, 271.8, -24.5], ["DNO", "delta-Normids", 329, 337.9, 334.7, 271.9, -25.1], ["DNO", "delta-Normids", 326.4, 344.1, 334.7, 271.9, -25.1], ["SAN", "62-Andromedids", null, null, 196.7, 214.37, 29.45], ["SAN", "62-Andromedids", 193.9, 199.9, 197, 214.37, 29.61], ["SAN", "62-Andromedids", 190, 200, 196.5, 214.6, 29.6], ["EPU", "epsilon-Ursae Minorids", null, null, 181.9, 276.28, 73.54], ["EPU", "epsilon-Ursae Minorids", 181.021, 182.994, 181.9, 274.88, 73.6], ["EPU", "epsilon-Ursae Minorids", 179.5, 183, 181, 265.53, 73.48], ["EPU", "epsilon-Ursae Minorids", 179, 183, 181.4, 268.41, 74.02], ["PIS", "29-Piscids", 202.3, 205, 204, 158.87, -4.19], ["PIS", "29-Piscids", 228.3, 234.9, 231.4, 131.96, -9.31], ["PIS", "29-Piscids", 219, 238, 231, 131.86, -9.62], ["PIS", "29-Piscids", 212, 238, 226, 137.74, -7.8], ["PIS", "29-Piscids", 218, 228, 221, 143.66, -7.79], ["PIS", "29-Piscids", 230.47, 233.658, 232.2, 130.87, -9.73], ["DHO", "delta-Horologiids", 163, 173, 168.5, 235.26, -58.84], ["DHO", "delta-Horologiids", 160, 175, 168.5, 235.65, -59.56], ["", "xi-Serpentids", 9.65, 36.63, 22.11, 244.28, 7.34], ["", "xi-Serpentids", null, null, 21.5, 246.08, 7.12]], working: [["SIA", "Southern iota-Aquariids", 112.7, 151.7, 131.7, 198.92, -3.55], ["SIA", "Southern iota-Aquariids", 128, 133, 129.5, 200.1, -3.3], ["SIA", "Southern iota-Aquariids", 109, 163, 141.1, 199.2, -3.6], ["NOA", "Northern October delta-Arietids", null, null, 201.7, 197.39, 5.91], ["NOA", "Northern October delta-Arietids", 200, 210, 205, 196.85, 2.53], ["NOA", "Northern October delta-Arietids", 195, 215, 208, 194.5, 2.8], ["SOA", "Southern October delta-Arietids", null, null, 198.5, 195.77, -2.79], ["SOA", "Southern October delta-Arietids", 191, 196, 196, 196.76, -4.18], ["SOA", "Southern October delta-Arietids", 188, 206, 201, 196.2, -4.3], ["DLM", "December Leonis Minorids", null, null, 262.2, 243.35, 21.1], ["DLM", "December Leonis Minorids", null, null, 261.7, 251.44, 21.1], ["DLM", "December Leonis Minorids", 253, 315, 268, 243.01, 20.91], ["DSE", "delta-Serpentids", null, null, 323.7, 272.12, 35.06], ["ZSE", "zeta-Serpentids", 3, 7, 4, 251.46, 18.65], ["PDF", "phi-Draconids", 358, 16, 7, 245.81, 89.31], ["DLI", "mu-Virginids", null, null, 39.7, 187.8, 8.59], ["DLI", "mu-Virginids", null, null, 37.3, 190.39, 5.52], ["DLI", "mu-Virginids", 24, 41, 32.1, 191.6, 5.4], ["ASC", "alpha-Scorpiids", 45, 66, 55.6, 199.7, 0.3], ["GDE", "gamma-Delphinids", null, null, 87, 261.41, 18.06], ["GDE", "gamma-Delphinids", 75, 82, 78.4, 269.6, 27.5], ["NSC", "Northern omega-Scorpiids", null, null, 73.6, 174.94, 6.86], ["NSA", "Northern mu-Sagittariids", null, null, 92.4, 180.12, 6.12], ["ZDR", "zeta-Draconids", 122, 126, 122, 33.15, 86.55], ["KAQ", "kappa-Aquariids", null, null, 180.5, 151.07, -2.95], ["KAQ", "kappa-Aquariids", 175.7, 198.7, 186.7, 155.28, 4.54], ["SLY", "September Lyncids", 165, 172, 167, 294.7, 32.27], ["SLY", "September Lyncids", 186, 189, 186, 278.78, 25.99], ["SLY", "September Lyncids", 163.68, 176.54, 169.05, 295.16, 33.35], ["SLY", "September Lyncids", 183, 188, 185.5, 279.4, 25.5], ["OCG", "October Cygnids", null, null, 195.9, 133.74, 68.52], ["ODR", "omicron-Draconids", null, null, 115.4, 212.51, 81.57], ["ODR", "omicron-Draconids", 90, 115, 110, 129.58, 78.11], ["ODR", "omicron-Draconids", 71, 108, 93, 136.2, 75.4], ["PVI", "January pi Virginids", 283.04, 296.7, 290.2, 242.96, 9.03], ["JCO", "January Comae Berenicids", 301, 307, 304, 241.57, 18.78], ["VEL", "Puppid-Velid II Complex", null, null, 325.7, 240.31, -65.5], ["VEL", "Puppid-Velid II Complex", null, null, 323.7, 200.77, -62.78], ["RGE", "rho-Geminids", null, null, 298.4, 171.26, 9.05], ["RGE", "rho-Geminids", null, null, 302.1, 166.13, 6.82], ["JSC", "Daytime Scutids", null, null, 281.1, 357.31, 15.42], ["XSA", "Daytime xi-Sagittariids", null, null, 296, 348.07, 4.05], ["XSA", "Daytime xi-Sagittariids", null, null, 305.6, 337.79, 0.9], ["XSA", "Daytime xi-Sagittariids", 269, 302, 286.9, 354.3, 6.3], ["PIH", "pi-Hydrids", null, null, 317.1, 259.09, -10.01], ["PIH", "pi-Hydrids", 315, 319, 319, 262.56, -11.5], ["PIH", "pi-Hydrids", 301.18, 329.89, 315.91, 261.23, -10.26], ["PIH", "pi-Hydrids", 194, 350, 285, 272.5, -13.3], ["ACE", "alpha-Centaurids", 309, 325, 314.2, 277, -40.8], ["OCN", "Centaurid I Complex", null, null, 302.7, 264.21, -61.47], ["OCN", "Centaurid I Complex", null, null, 323.4, 245.1, -64.17], ["API", "alpha-Pictorids", null, null, 325.7, 213.16, -81.67], ["API", "alpha-Pictorids", null, null, 325.7, 292.17, -80.18], ["DCH", "delta-Chamaeleontids", null, null, 324.7, 302.99, -62.73], ["DCH", "delta-Chamaeleontids", null, null, 325.7, 287.44, -65.68], ["DCH", "delta-Chamaeleontids", null, null, 325.7, 283.56, -59.21], ["DCH", "delta-Chamaeleontids", 330, 336, 334.8, 302.2, -66.5], ["DCH", "delta-Chamaeleontids", 332, 337, 334.5, 302.1, -66.6], ["BTU", "beta-Tucanids", null, null, 358.7, 300.52, -73.87], ["BTU", "beta-Tucanids", null, null, 358.7, 291.04, -72.61], ["BTU", "beta-Tucanids", 351.6, 352.6, 352.3, 304.3, -76.8], ["NDL", "Northern delta-Leonids", null, null, 336, 186.69, 9.99], ["NDL", "Northern delta-Leonids", null, null, 331.4, 178.82, 7.26], ["NDL", "Northern delta-Leonids", null, null, 338.8, 175.34, 9.55], ["SDL", "Southern delta-Leonids", null, null, 326.4, 168.36, 1.56], ["SDL", "Southern delta-Leonids", null, null, 314.5, 181.61, -9], ["DXC", "Daytime chi-Capricornids", null, null, 312, 13.82, 19.95], ["DXC", "Daytime chi-Capricornids", 293, 302, 299.6, 361.8, -11.2], ["DCS", "Daytime Capricornids-Sagittariids", null, null, 325.1, 345.67, -6.11], ["DCS", "Daytime Capricornids-Sagittariids", null, null, 324.7, 348.29, -4.16], ["DCS", "Daytime Capricornids-Sagittariids", null, null, 309.8, 349.02, 6.4], ["DCS", "Daytime Capricornids-Sagittariids", null, null, 314, 344.78, 5.18], ["DCS", "Daytime Capricornids-Sagittariids", 294, 315, 301, 359.24, -9.33], ["DCS", "Daytime Capricornids-Sagittariids", 304, 319, 311.5, 355.7, -8.5], ["DEQ", "Daytime epsilon-Aquariids", null, null, 315.8, 355.66, 11.04], ["DCQ", "Daytime c-Aquariids", null, null, 324.7, 13.59, -16.7], ["GNO", "gamma-Normids", null, null, 358.7, 266.69, -32.69], ["GNO", "gamma-Normids", null, null, 359.7, 255.49, -20.59], ["GNO", "gamma-Normids", 2, 7, 4, 248.99, -28.97], ["GNO", "gamma-Normids", null, null, 352.7, 263.1, -28.59], ["LCE", "lambda-Centaurids", null, null, 359.7, 211.01, -54.87], ["DPA", "delta-Pavonids", null, null, 9.7, 283.23, -42.55], ["DPA", "delta-Pavonids", 0, 16, 10.4, 283.6, -39.5], ["NHY", "nu-Hydrids", null, null, 4.6, 160.02, -18.63], ["NHY", "nu-Hydrids", null, null, 343, 177.26, -0.6], ["NHY", "nu-Hydrids", null, null, 358.7, 164.47, -12.71], ["NVI", "Northern March Virginids", null, null, 358, 186.29, 4.54], ["SVI", "Southern March Virginids", null, null, 2, 181.1, -7.75], ["SVI", "Southern March Virginids", null, null, 355.7, 176.42, -0.29], ["MCA", "March Cassiopeiids", null, null, 351.2, 34.93, 45.18], ["MCA", "March Cassiopeiids", null, null, 349.7, 37.79, 41.43], ["MKA", "Daytime kappa-Aquariids", null, null, 359.7, 337.64, 1.02], ["MKA", "Daytime kappa-Aquariids", null, null, 354.4, 344.46, 0.84], ["MKA", "Daytime kappa-Aquariids", 336, 349, 343.7, 339.7, 4], ["QPE", "Daytime q-Pegasids", null, null, 354.5, 3.62, 14.72], ["DME", "delta-Mensids", 342, 16, 359.7, 283.8, -75.9], ["PUM", "April psi-Ursae Majorids", null, null, 27.1, 81.54, 31.23], ["PUM", "April psi-Ursae Majorids", null, null, 28.9, 101.47, 39.44], ["NGV", "Northern gamma-Virginids", null, null, 24.3, 148.98, 16.6], ["SGV", "Southern gamma-Virginids", null, null, 33.4, 156.43, -12.81], ["SLE", "sigma-Leonids", null, null, 9.4, 181.62, 7.96], ["SLE", "sigma-Leonids", 21, 24, 23, 173.61, 10.96], ["SLE", "sigma-Leonids", 10, 55, 27.1, 170.1, 12.3], ["ABO", "alpha-Bootids", null, null, 36.9, 172.25, 32.12], ["GLI", "gamma-Librids", null, null, 15.9, 210.38, 3.97], ["XLI", "April chi-Librids", null, null, 28.6, 210.3, 1.47], ["DCP", "Daytime chi-Piscids", null, null, 19.1, 6.86, 11.64], ["MDR", "mu-Draconids", null, null, 20.6, 285.44, 79.63], ["LPE", "Daytime lambda-Pegasids", null, null, 29.7, 323.58, 24.91], ["LPE", "Daytime lambda-Pegasids", 38, 55, 47.6, 325.5, 17.9], ["CAU", "beta-Coronae Australids", null, null, 54.7, 226.48, -17.1], ["PAQ", "phi-Aquariids", null, null, 59.7, 290.54, 0.22], ["MLV", "May lambda-Virginids", null, null, 43.4, 181.99, -15.4], ["NOP", "Northern May Ophiuchids", null, null, 49.7, 199.75, 7.95], ["NOP", "Northern May Ophiuchids", 47, 53, 52, 184.72, 11.52], ["NOP", "Northern May Ophiuchids", null, null, 58.3, 196.37, 6.2], ["NOP", "Northern May Ophiuchids", 45, 75, 58.6, 198.9, 8.7], ["SOP", "Southern May Ophiuchids", null, null, 59.8, 199.25, -1.02], ["SOP", "Southern May Ophiuchids", null, null, 65.2, 193.98, -3.61], ["SOP", "Southern May Ophiuchids", 44, 50, 47, 192.97, 5.06], ["SOP", "Southern May Ophiuchids", 51, 57, 54, 194.25, 4.84], ["SOP", "Southern May Ophiuchids", 58, 64, 61, 191.25, 6.92], ["SOP", "Southern May Ophiuchids", 65, 75, 70, 178.18, 11], ["SOP", "Southern May Ophiuchids", 40.016, 68, 51.3, 189.54, -3.96], ["SOP", "Southern May Ophiuchids", 51, 80, 65.4, 197.8, -6.7], ["EAU", "epsilon-Aquilids", null, null, 59.5, 228.55, 38.06], ["EAU", "epsilon-Aquilids", 58, 73, 63, 237.63, 41.31], ["EAU", "epsilon-Aquilids", 37, 90, 69.9, 233.6, 36.4], ["DEA", "Daytime epsilon-Arietids", null, null, 48.1, 359.87, 3.98], ["DEA", "Daytime epsilon-Arietids", null, null, 63, 359.32, 3.21], ["NMA", "Northern Daytime May Arietids", null, null, 55, 345.62, 3.06], ["NMA", "Northern Daytime May Arietids", null, null, 62.8, 347.28, 1.49], ["NMA", "Northern Daytime May Arietids", 36, 71, 55.8, 347, 3.5], ["ICA", "iota-Cassiopeiids", null, null, 56.7, 9.69, 49.47], ["CET", "pi-Cetids", null, null, 96, 281.53, -20.43], ["TAQ", "tau-Aquariids", null, null, 98, 240.84, -4.04], ["NSS", "Northern sigma-Sagittariids", null, null, 93, 199.59, 7.6], ["NSS", "Northern sigma-Sagittariids", null, null, 85.9, 191.34, 3.25], ["SSS", "Southern sigma-Sagittariids", null, null, 87.4, 190.35, -2.07], ["SCU", "Scutids", null, null, 95.6, 186.82, 23.98], ["TAS", "Daytime theta-Aurigids", null, null, 96, 356.94, 7.99], ["PHE", "July Phoenicids", 101.7, 116.7, 110.3, 252.53, -55.03], ["PHE", "July Phoenicids", 101, 119, 110.7, 249.6, -54.4], ["BCA", "beta-Cassiopeiids", null, null, 126.2, 263.05, 54.02], ["BCA", "beta-Cassiopeiids", 121, 126, 122.9, 258.5, 55], ["SCA", "sigma-Capricornids", null, null, 110.2, 199.57, 3.31], ["SCA", "sigma-Capricornids", 102, 122, 118, 200.51, 4.6], ["SCA", "sigma-Capricornids", 90, 126, 114.2, 199.9, 4.6], ["MSE", "mu-Serpentids", null, null, 114.7, 121.1, 30.95], ["KPA", "kappa-Pavonids", null, null, 114.83, 158.57, -43.62], ["OCY", "omicron-Cygnids", null, null, 116.7, 214.37, 63.21], ["OCY", "omicron-Cygnids", 100, 136, 118.7, 221.2, 66.8], ["DBA", "Daytime beta-Andromedids", null, null, 100.5, 287.61, 27.93], ["EUM", "epsilon-Ursae Majorids", null, null, 105.8, 45.04, 58.19], ["EUM", "epsilon-Ursae Majorids", 78, 95, 89, 108.65, 68.31], ["XRI", "Daytime xi-Orionids", null, null, 121.2, 332.41, -8.39], ["XRI", "Daytime xi-Orionids", null, null, 117.7, 340.75, -7.2], ["XRI", "Daytime xi-Orionids", 131, 133, 131.5, 330.93, -6.28], ["XRI", "Daytime xi-Orionids", 122, 151, 131, 331.3, -7.4], ["DMC", "Daytime mu-Cancrids", null, null, 128.7, 351.07, 2.18], ["DMC", "Daytime mu-Cancrids", null, null, 124.1, 342.57, 2.42], ["BPE", "beta-Perseids", 132, 143, 135, 279.18, 22.74], ["BPE", "beta-Perseids", 117.5, 145.05, 129.67, 293.97, 28], ["TRI", "August Triangulids", null, null, 139.8, 265.34, 14.96], ["BIN", "beta-Indids", null, null, 165.5, 155.3, -40.45], ["ADC", "August delta-Capricornids", null, null, 147.7, 178.3, -3.22], ["ADC", "August delta-Capricornids", 142, 144, 143.1, 180.04, 2.33], ["ADC", "August delta-Capricornids", null, null, 143.71, 180.02, 2.23], ["ADC", "August delta-Capricornids", 142, 145, 143.7, 180, 2.3], ["ESE", "eta-Serpentids", null, null, 150.2, 138.42, 18.55], ["GDO", "gamma-Doradids", null, null, 157, 237.11, -67.89], ["GDO", "gamma-Doradids", 153, 165, 160.5, 239.4, -69.1], ["ZCA", "Daytime zeta-Cancrids", null, null, 146.9, 331.73, -1.54], ["ZCA", "Daytime zeta-Cancrids", 140, 167, 160, 335.08, -4.82], ["ZCA", "Daytime zeta-Cancrids", 138, 165, 151, 335, -5.9], ["GLE", "Daytime gamma-Leonids", null, null, 141.8, 356.33, -3.15], ["DXL", "Daytime chi-Leonids", null, null, 154.9, 345.19, -1.89], ["XAU", "xi-Aurigids", 162, 168, 165.9, 297.5, 39.1], ["EER", "epsilon-Eridanids", null, null, 155.7, 249.33, -32.7], ["AOR", "September alpha-Orionids", null, null, 182.8, 263.82, -14.39], ["SPI", "Southern delta-Piscids", null, null, 184, 199.73, -4.42], ["SPI", "Southern delta-Piscids", null, null, 184, 195.21, -2.69], ["SPI", "Southern delta-Piscids", null, null, 183.6, 196.15, -5.6], ["SPI", "Southern delta-Piscids", null, null, 182.9, 188.35, -16.97], ["SPI", "Southern delta-Piscids", 165, 185, 176, 200, -3.79], ["SPI", "Southern delta-Piscids", 155, 191, 178.8, 203.3, -4.6], ["GSA", "September gamma-Sagittariids", null, null, 170.8, 99.9, -7.56], ["SAR", "September mu-Arietids", null, null, 183.3, 200.31, 6.75], ["SAR", "September mu-Arietids", null, null, 179.5, 213.2, 6.41], ["SAR", "September mu-Arietids", null, null, 180.2, 208.72, 8.3], ["SAR", "September mu-Arietids", null, null, 178.3, 211.32, 1.05], ["SAR", "September mu-Arietids", 165, 197, 184.1, 205.2, 6.9], ["NDR", "nu-Draconids", null, null, 162.6, 88.14, 82.92], ["DDl", "Daytime delta-Leonids", null, null, 182.8, 341.82, 16.67], ["GVI", "Daytime gamma-Virginids", null, null, 166.5, 1.41, -1.11], ["DAU", "October delta-Aurigids", null, null, 191.7, 254.35, 27.05], ["SOR", "sigma-Orionids", null, null, 191.7, 253.84, -26.38], ["SOR", "sigma-Orionids", 180, 204, 187, 260.72, -22.92], ["ZTA", "zeta-Taurids", null, null, 194.2, 238.12, -1.44], ["ZTA", "zeta-Taurids", 199, 204, 203, 236.75, -10.87], ["OLY", "October Lyncids", null, null, 206, 259.51, 26.5], ["NAU", "nu-Aurigids", null, null, 208, 239.97, 16.09], ["ICS", "October iota-Cassiopeiids", null, null, 209, 211.92, 47.86], ["BCN", "Daytime beta-Cancrids", 212, 221, 214, 259.21, -27.9], ["OCC", "October Capricornids", null, null, 190, 112.47, 11.26], ["OCC", "October Capricornids", null, null, 203.8, 110.26, 2.83], ["OCC", "October Capricornids", null, null, 189.7, 113.27, 9.74], ["OCC", "October Capricornids", 186, 192, 189.6, 107.4, 19.1], ["EPC", "October epsilon-Piscids", null, null, 188.9, 178.09, 5.95], ["EPC", "October epsilon-Piscids", 194, 198, 196, 170.75, 12.35], ["LCY", "lambda-Cygnids", null, null, 190.3, 163.88, 36.77], ["GPS", "gamma-Piscids", null, null, 229.8, 149.95, 1.52], ["SSA", "sigma-Arietids", null, null, 202.7, 203.65, -2.74], ["SSA", "sigma-Arietids", 200, 210, 206, 207.99, 3.44], ["GPU", "October gamma-Puppids", null, null, 202.7, 283.04, -64.96], ["DFV", "Daytime psi-Virginids", null, null, 202.3, 353.79, -3.26], ["OUI", "October Ursae Minorids", 206, 214, 211, 232.23, 82.18], ["PAR", "psi1-Aurigids", null, null, 219.3, 233.56, 26.59], ["NHD", "November Hydrids", 230, 240, 233.5, 261.4, -24.7], ["IAR", "November iota-Aurigids", null, null, 222.3, 216.1, 10.34], ["IVI", "Daytime iota-Virginids", null, null, 224.3, 344.94, 8.1], ["ALY", "alpha-Lyncids", 266, 274, 272, 218.06, 23.11], ["ALY", "alpha-Lyncids", 262, 270, 267.3, 233.8, 31.1], ["CMI", "December Canis Minorids", 243, 265, 252, 210.13, -8.42], ["CMI", "December Canis Minorids", 250.503, 308.917, 273.8, 207.12, -8.75], ["CMI", "December Canis Minorids", 240, 264, 253.2, 211.8, -9], ["ORN", "Northern chi-Orionids", null, null, 257.3, 187.19, 2.18], ["ORN", "Northern chi-Orionids", null, null, 266, 190.57, 2.63], ["ORN", "Northern chi-Orionids", 253, 287, 258, 185.87, 2.41], ["ORN", "Northern chi-Orionids", 240.083, 290.708, 267.9, 188.8, 1.93], ["ORN", "Northern chi-Orionids", 239, 270, 258, 190, 2.2], ["DAR", "December alpha-Aurigids", null, null, 270.7, 175.75, 12.12], ["GTI", "gamma-Triangulids", null, null, 273.7, 140.43, 23.8], ["DDC", "Daytime delta-Scorpiids", null, null, 254.4, 354.64, -4.51], ["KLI", "Daytime kappa-Librids", null, null, 258.8, 335.45, -2.12], ["NAN", "nu-Andromedids", null, null, 287, 108.21, 28.93], ["XCE", "xi-Cetids", null, null, 286.3, 111.65, -6.38], ["JGD", "January gamma-Delphinids", null, null, 289.7, 30.32, 34.6], ["ACC", "alpha-Cancrids", null, null, 304.2, 192.45, -10.1], ["JNO", "January nu-Orionids", null, null, 293.2, 155.5, -11.43], ["FAO", "February alpha-Orionids", null, null, 318, 130.78, -14.03], ["MLY", "March Lyncids", null, null, 340.1, 134.5, 29.68], ["ACO", "April alpha-Comae Berenicids", null, null, 22.8, 160.18, 26.23], ["OPL", "pi-Leonids", null, null, 218.1, 288.1, -5.2], ["OMA", "Omicron-Ursae Majorids", null, null, 229.6, 233.46, 47.69], ["FTA", "omega-Taurids", 238, 245, 242, 183.96, -6.29], ["FTA", "omega-Taurids", 239, 246, 242.6, 183.9, -6.4], ["NER", "November epsilon-Eridanids", null, null, 240.8, 167.47, -25.1], ["DSA", "Southern December delta-Arietids", null, null, 259.6, 168.47, -6.07], ["DNA", "Northern December delta-Arietids", null, null, 251.1, 166.63, 9.61], ["ZPU", "zeta-Puppids", null, null, 254.7, 249.11, -60.42], ["PUP", "gamma-Puppids", null, null, 255, 250.69, -62.21], ["PVE", "b-Puppids", null, null, 256.3, 255.86, -60.51], ["LVL", "lambda-Velids", null, null, 269.7, 249.5, -59.55], ["LVL", "lambda-Velids", 240, 269, 253.8, 269.6, -60.9], ["CVE", "c-Velids", null, null, 273, 248.48, -58.8], ["CVE", "c-Velids", 270, 278, 274.4, 255.3, -59.8], ["SPU", "sigma-Puppids", null, null, 253.7, 218.89, -67.5], ["COL", "Columbids", null, null, 244.7, 199.15, -57.35], ["TPU", "tau-Puppids", null, null, 270.7, 209.47, -71.98], ["PIP", "January pi-Puppids", null, null, 290.7, 198.82, -63.32], ["GVE", "gamma-Velids", null, null, 288, 222.46, -63.28], ["APY", "January alpha-Pyxidids", null, null, 304.7, 203.58, -49.3], ["DVE", "delta-Velids", null, null, 319.7, 212.46, -67.81], ["ECA", "epsilon-Carinids", null, null, 263.7, 269.37, -70.37], ["ECR", "eta-Carinids", null, null, 280.7, 281.06, -59.61], ["ACR", "alpha-Crucids", null, null, 299.7, 285.1, -51.25], ["ACR", "alpha-Crucids", 259, 305, 277.7, 278.2, -56.5], ["OCA", "omega-Centaurids", null, null, 322.7, 245.78, -50.56], ["BHD", "beta-Hydrids", null, null, 320.7, 240.26, -28.22], ["TCN", "theta-Centaurids", null, null, 322.7, 259.76, -25.94], ["MVE", "mu-Velids", null, null, 262, 275.35, -46.79], ["MVE", "mu-Velids", 254, 286, 268.7, 271.2, -45.2], ["EPR", "epsilon-Perseids", 92, 107, 95.5, 328.69, 17.27], ["EPR", "epsilon-Perseids", 86, 91, 88, 332.62, 17.98], ["EPR", "epsilon-Perseids", 76, 106, 90.1, 331.3, 17.3], ["EPG", "epsilon-Pegasids", 104, 106, 105.5, 228.56, 26.51], ["EPG", "epsilon-Pegasids", 101, 109, 109, 228.24, 23.52], ["EPG", "epsilon-Pegasids", 105, 120, 113.2, 222.3, 21.6], ["BEQ", "beta-Equuleids", 104, 112, 106.5, 220.39, 22.55], ["BEQ", "beta-Equuleids", 77, 98, 91, 216.74, 20.06], ["BEQ", "beta-Equuleids", 106, 120, 115.2, 208.1, 16.6], ["FHE", "f-Herculids", null, null, 346, 280.5, 64.42], ["FHE", "f-Herculids", 336, 351, 344, 287.59, 64.93], ["FHE", "f-Herculids", 325, 361, 344.6, 281.8, 60.6], ["BPG", "beta-Pegasids", 24, 49, 36, 327.38, 29.08], ["BPG", "beta-Pegasids", 36, 48, 42, 326.35, 30.25], ["BPG", "beta-Pegasids", 25, 48, 34.7, 329.4, 28.8], ["LLY", "lambda-Lyrids", 32, 54, 41, 248.32, 51.02], ["MAL", "May Lacertids", 42, 48, 42, 319.44, 50.15], ["MAL", "May Lacertids", 37, 48, 41.7, 322.5, 47.2], ["DTR", "Daytime Triangulids", 44, 46, 46, 358.9, 18.74], ["DTR", "Daytime Triangulids", 29, 80, 59.9, 352.5, 19.9], ["ZOP", "zeta-Ophiuchids", 44, 48, 47, 207.03, 18.2], ["SCT", "sigma-Cetids", 49, 51, 49, 341.93, -29.29], ["DDT", "Daytime delta-Triangulids", 52, 56, 53, 351.26, 18.53], ["XIC", "Daytime xi2-Cetids", 54, 57, 54, 342.91, -5.52], ["MVL", "May Vulpeculids", 54, 82, 54, 238.56, 44.6], ["PHP", "phi-Pegasids", 51, 55, 54, 313.02, 19.59], ["TOP", "tau-Ophiuchids", 54, 57, 55, 214.27, 17.04], ["MZC", "May zeta-Cygnids", 59, 61, 60, 272.76, 43.32], ["PSP", "psi-Pegasids", 61, 65, 63, 310.57, 24.91], ["TSR", "theta-Serpentids", 60, 74, 65, 220.92, 28.67], ["TSR", "theta-Serpentids", 57, 65, 62.1, 225.8, 26.6], ["ZER", "zeta-Eridanids", 93, 97, 93, 314.2, -21.9], ["KCT", "kappa-Cetids", 94, 98, 94, 315.81, -13.57], ["BCM", "beta-Camelopardalids", 99, 112, 100, 331.09, 38.23], ["JBP", "July beta-Pegasids", 99, 101, 100, 265.75, 35.48], ["JBP", "July beta-Pegasids", 99, 111, 105.5, 239, 30.4], ["OPG", "omicron-Pegasids", 99, 101, 100, 252.62, 37.5], ["JAD", "July Andromedids", 97, 101, 101, 310.06, 32.69], ["JTR", "July Taurids", 95, 112, 104, 324.6, -20.47], ["JTR", "July Taurids", 100, 112, 105, 324.8, -19.9], ["MIC", "Microscopiids", 90, 115, 104, 209.87, -12.2], ["MIC", "Microscopiids", 90, 111, 100.3, 207.6, -13.3], ["APG", "alpha-Pegasids", 105, 107, 106, 255.74, 18.71], ["TPR", "theta-Perseids", 105, 110, 106, 308.04, 30.08], ["ISC", "iota-Sculptorids", 126, 129, 128, 224.61, -27.64], ["AOE", "August omicron-Eridanids", 132, 136, 134, 289.47, -29.64], ["ALN", "August Lyncids", 116, 136, 135, 334.99, 33.71], ["ALN", "August Lyncids", 127, 179, 159.1, 329.5, 31.7], ["DMO", "Daytime Monocerotids", 136, 138, 137, 339.58, -24.34], ["GER", "gamma-Eridanids", 138, 140, 138, 277.47, -37.53], ["ACT", "August Cetids", 153, 156, 153, 211.2, -7.92], ["KDR", "kappa-Draconids", 155, 161, 158, 332.4, 63.73], ["DPL", "Daytime pi-Leonids", 172, 182, 174, 330.93, -4.78], ["DPL", "Daytime pi-Leonids", 162, 184, 174.7, 334.4, -4.5], ["BUM", "beta-Ursae Majorids", 183, 187, 184, 312.55, 43.97], ["LDR", "lambda-Draconids", 195, 212, 196, 280.6, 57.4], ["OLP", "October Leporids", 196, 206, 203, 236.78, -36.94], ["OLP", "October Leporids", 195, 214, 203.4, 235.6, -34.6], ["AUM", "alpha-Ursae Majorids", 198, 214, 209, 288.13, 54.36], ["OBC", "October beta-Camelopardalids", 200, 215, 214, 220.67, 33.99], ["OBC", "October beta-Camelopardalids", 194, 216, 205, 214.26, 33.47], ["OBC", "October beta-Camelopardalids", 158, 234, 192.3, 212, 31.5], ["OKD", "October kappa-Draconids", 215, 224, 216, 286.72, 55.78], ["OME", "omega-Eridanids", 232, 235, 234, 197.15, -27.65], ["NDD", "November delta-Draconids", 240, 242, 241, 151.48, 86.62], ["NID", "November i-Draconids", 221, 264, 241, 270.09, 62.49], ["NID", "November i-Draconids", 239, 268, 242, 260.95, 63.25], ["NID", "November i-Draconids", 230, 259, 243.6, 258.6, 61.4], ["RBO", "rho-Bootids", 241, 243, 242, 317.57, 42.9], ["RBO", "rho-Bootids", 239, 259, 248.7, 312.3, 46.5], ["GCM", "gamma-Canis Majorids", 255, 258, 257, 216.37, -33.15], ["DTA", "December theta-Aurigids", 261, 263, 261, 191.47, 13.19], ["NGM", "nu-Geminids", 261, 263, 262, 196.59, -5.07], ["DCM", "December Canis Majorids", 264, 266, 266, 210.98, -35.97], ["DCM", "December Canis Majorids", 268, 273, 272, 210.24, -32.93], ["DHY", "December Hydrids", 261, 281, 266, 231.48, -28.16], ["BMO", "beta-Monocerotids", 271, 273, 271, 191.23, -31.79], ["BSX", "beta-Sextantids", 286, 293, 292, 229.04, -6.08], ["JHY", "January Hydrids", 281, 294, 292, 228.76, -32.08], ["JHY", "January Hydrids", 290, 294, 291.1, 226.7, -33.6], ["CVN", "Canum Venaticids", 291, 296, 293, 246.66, 47.63], ["MHY", "mu-Hydrids", 299, 306, 300, 224.73, -29.24], ["MHY", "mu-Hydrids", 288, 312, 306.1, 223.3, -26.5], ["FCB", "February Comae Berenicids", 323, 325, 324, 208.99, 28.93], ["OEE", "October eta-Eridanids", 200, 202, 201, 199.19, -25.92], ["KHY", "kappa-Hydrids", 281, 283, 283, 223.01, -27.3], ["NCY", "nu-Cygnids", 28, 44, 30, 293.73, 56.46], ["NCY", "nu-Cygnids", 26, 40, 31.5, 298.2, 57.1], ["DPI", "delta-Piscids", 89, 93, 92, 280.17, 0.75], ["DPI", "delta-Piscids", 88, 102, 92, 280.49, 0.72], ["DPI", "delta-Piscids", 90.08, 96.51, 93.52, 280.1, 0.08], ["DPI", "delta-Piscids", 87, 98, 90.8, 280.5, 1], ["FOP", "f-Ophiuchids", 96, 100, 98, 167.81, 31.89], ["MUL", "mu-Lyrids", 113, 118, 116, 159.24, 62.78], ["ATR", "alpha-Triangulids", 119, 124, 120, 276.84, 15.22], ["AUP", "August Piscids", 130, 137, 132, 242.22, 13.82], ["SIC", "September iota-Cassiopeiids", 166, 171, 169, 251.22, 46.97], ["SIC", "September iota-Cassiopeiids", 156, 176, 167, 248.89, 47.36], ["SIC", "September iota-Cassiopeiids", 150, 176, 167.5, 252.1, 46.5], ["ETT", "eta-Taurids", 211, 221, 211, 207.68, 3.93], ["BHE", "beta-Herculids", 322, 326, 324, 274.56, 44.35], ["DAC", "Daytime April Cetids", null, null, 29.7, 341.73, -8.02], ["CCA", "chi-Capricornids", null, null, 58.1, 252.08, -5.73], ["MMI", "May Microscopiids", null, null, 57.9, 242.64, -23.35], ["MMI", "May Microscopiids", 47, 87, 72, 243.6, -26.4], ["SOL", "September-October Lyncids", 186, 189, 186, 278.7, 25.58], ["SOL", "September-October Lyncids", 170.26, 189.42, 179.59, 283.32, 27.32], ["SOL", "September-October Lyncids", 174, 187, 180.3, 294.9, 26.8], ["PSA", "psi-Aurigids", 194, 199, 199, 264.31, 19.34], ["PSA", "psi-Aurigids", 185.78, 212.39, 199.42, 273.24, 21.91], ["DCR", "Daytime Craterids", null, null, 158, 17.95, -18.46], ["DCR", "Daytime Craterids", 140, 159, 154, 20.3, -20.2], ["NBO", "nu-Bootids", null, null, 299.18, 260.04, 21.74], ["ETP", "eta-Pegasids", null, null, 135.4, 215.9, 39.74], ["BAR", "beta-Arietids", null, null, 135.38, 259.1, 9.46], ["MPR", "mu-Perseids", null, null, 139.64, 296.29, 27.51], ["MPR", "mu-Perseids", 117, 145, 130.6, 293.7, 28.4], ["GCP", "gamma-Cepheids", null, null, 234.99, 201.58, 58.06], ["NLY", "November Lyncids", null, null, 237.92, 253.17, 23.66], ["MLE", "mu-Leonids", null, null, 235.7, 259.64, 13.73], ["ASX", "alpha-Sextantids", null, null, 237.37, 280.36, -12.99], ["ASX", "alpha-Sextantids", null, null, 231.4, 281.83, -14.69], ["ASX", "alpha-Sextantids", 227, 235, 232, 280.35, -15.54], ["ASX", "alpha-Sextantids", 200.37, 249.83, 227.39, 282.5, -16.19], ["NLM", "November Leonis Minorids", null, null, 237.99, 272.51, 23.44], ["NLD", "November lambda-Draconids", null, null, 236.07, 254.65, 59.1], ["RLE", "rho-Leonids", null, null, 262.18, 253.31, -4.62], ["DCL", "December Leonids", null, null, 262.19, 247.34, 9.81], ["MPS", "May psi-Scorpiids", null, null, 61.5, 183, 10.61], ["MPS", "May psi-Scorpiids", null, null, 61.7, 181.99, 10.57], ["MPS", "May psi-Scorpiids", 55, 72, 63, 182.63, 10.5], ["MPS", "May psi-Scorpiids", 50.307, 88.252, 67.6, 179.09, 12.09], ["MPS", "May psi-Scorpiids", 37, 106, 70.6, 177.6, 12.5], ["JEC", "June epsilon-Cygnids", null, null, 82.3, 248.13, 47.78], ["JEC", "June epsilon-Cygnids", null, null, 83, 248.72, 47.27], ["JEC", "June epsilon-Cygnids", 82, 85, 83, 249.76, 47.61], ["JEC", "June epsilon-Cygnids", 81.88, 83.5, 82.51, 249.07, 47.85], ["JEC", "June epsilon-Cygnids", 81, 84, 82.4, 249, 47.8], ["JEO", "June epsilon-Ophiuchids", null, null, 84.1, 161.87, 16.33], ["JEO", "June epsilon-Ophiuchids", 77, 96, 89, 155.38, 12.42], ["JEO", "June epsilon-Ophiuchids", 92.43, 95.53, 92.9, 152.3, 13.57], ["JEO", "June epsilon-Ophiuchids", 80, 97, 91.8, 153.5, 12.9], ["LOP", "lambda-Ophiuchids", null, null, 84.5, 171.97, 19.14], ["LOP", "lambda-Ophiuchids", null, null, 85.9, 171.15, 17.48], ["JGP", "July gamma-Pegasids", null, null, 120.5, 141.62, 36.56], ["KLY", "kappa-Lyrids", null, null, 126.9, 154.48, 56.44], ["KLY", "kappa-Lyrids", null, null, 125.9, 153.9, 58.03], ["KLY", "kappa-Lyrids", 119, 129, 125, 155.21, 56.7], ["AOC", "August omicron-Cetids", null, null, 138.5, 250.19, -11.44], ["AOC", "August omicron-Cetids", null, null, 136.8, 250.48, -10.28], ["AOC", "August omicron-Cetids", 133, 144, 138, 249.68, -11.5], ["AMD", "August mu-Draconids", null, null, 145.4, 73.17, 79.28], ["AMD", "August mu-Draconids", null, null, 144.4, 78.52, 79.12], ["SOO", "September omicron-Orionids", null, null, 185.6, 253.65, -10.94], ["SOO", "September omicron-Orionids", null, null, 185.7, 254.63, -12.51], ["OML", "October mu-Leonids", null, null, 218.6, 281.34, 15.75], ["OML", "October mu-Leonids", null, null, 219.7, 280.88, 15.34], ["OML", "October mu-Leonids", 216, 221, 219, 281.38, 15.38], ["NZP", "November zeta-Perseids", null, null, 240.4, 190.44, 11.66], ["NZP", "November zeta-Perseids", 231, 244, 240, 191.3, 10.78], ["NZP", "November zeta-Perseids", 230, 251, 239.9, 191.1, 11.5], ["DGE", "December delta-Eridanids", null, null, 249.3, 176.05, -35.3], ["DGE", "December delta-Eridanids", 243, 258, 254, 176.81, -29.93], ["DCC", "December delta-Cancrids", null, null, 249.5, 241.13, -4.95], ["DCC", "December delta-Cancrids", 244, 254, 248, 240.61, -4.98], ["DEC", "December epsilon-Craterids", null, null, 251.9, 279.21, -14.72], ["DEC", "December epsilon-Craterids", 247, 256, 253, 278.3, -15.4], ["DEC", "December epsilon-Craterids", 250.87, 317.78, 279.2, 273.3, -13.24], ["DEL", "December Lyncids", null, null, 253.1, 225.27, 29.45], ["DEL", "December Lyncids", 251, 255, 252, 225.2, 29.46], ["DEL", "December Lyncids", 230.23, 259.77, 245.53, 229.76, 31.14], ["DEL", "December Lyncids", 245, 255, 251.8, 226.4, 31.2], ["DMH", "December mu-Hydrids", null, null, 264.8, 259.76, -32.49], ["DMH", "December mu-Hydrids", 265, 274, 269, 260.62, -32.8], ["DMH", "December mu-Hydrids", 250.52, 289.81, 271.78, 259.78, -31.94], ["JPV", "January phi-Virginids", null, null, 285.6, 291.46, 17.28], ["JPV", "January phi-Virginids", null, null, 288.2, 290.88, 16.55], ["JPV", "January phi-Virginids", 272, 313, 289, 291.27, 16.91], ["NNA", "99-Aquariids", null, null, 128.4, 217.08, -20.5], ["UAN", "upsilon-Andromedids", null, null, 98, 297.67, 31.37], ["UAN", "upsilon-Andromedids", 87, 104, 96, 288.43, 33.77], ["KVI", "kappa-Virginids", 345, 25, 6, 202.86, 3.28], ["FLY", "15-Lyncids", 193, 211, 202, 255.44, 31.44], ["EPV", "epsilon-Virginids", 245, 267, 258, 294.84, 13.32], ["AHE", "April 102-Herculids", 29, 37, 33.8, 240.41, 41.89], ["AHE", "April 102-Herculids", 31, 36, 33.7, 238.5, 42.9], ["MBC", "May beta-Capricornids", 53, 66, 56.8, 244.94, 4.28], ["MBC", "May beta-Capricornids", 49, 64, 58, 244.68, 4.07], ["MBC", "May beta-Capricornids", 49.43, 61.87, 55.32, 245.98, 4.48], ["MBC", "May beta-Capricornids", 45, 71, 56.5, 245.5, 4.5], ["SAP", "Southern alpha-Pegasids", 102, 112, 112, 244.46, 14.3], ["ICY", "iota-Cygnids", 203, 237, 218.4, 112.07, 70.41], ["ICY", "iota-Cygnids", 210.383, 229.533, 219.1, 110.4, 71.61], ["UUM", "upsilon-Ursae Majorids", 234, 244, 240.4, 245.8, 43.03], ["JZD", "January zeta-Draconids", 274, 290, 283.9, 265.16, 81.69], ["MLD", "May lambda-Draconids", 35, 74, 52, 66.22, 55.92], ["FOA", "51-Andromedids", 130, 143, 136, 264.84, 34.58], ["THC", "theta-Cetids", 129, 147, 137, 240.31, -18.39], ["THC", "theta-Cetids", 129, 139, 132.9, 240.6, -18.5], ["FSO", "47-Ophiuchids", 311, 325, 320, 298.4, 18.9], ["FSO", "47-Ophiuchids", 312, 326, 318.3, 298.9, 18.8], ["KAU", "kappa-Aurigids", 198, 218, 208, 244.63, 9.79], ["KAU", "kappa-Aurigids", null, null, 207.4, 243.2, 8.56], ["FFA", "55-Arietids", 206, 221, 214, 200.45, 12.33], ["FFA", "55-Arietids", null, null, 215.1, 201.14, 11.23], ["ACP", "alpha-Cepheids", 265, 297, 281, 94.18, 70.27], ["TCR", "theta-Craterids", 269, 297, 283, 256.2, -8.42], ["SSD", "66-Draconids", 242, 270, 255.2, 101.56, 75.57], ["DES", "delta-Sextantids", 248, 278, 263.3, 257.08, -10.33], ["JNH", "January nu-Hydrids", 281, 297, 289.6, 237.51, -18.23], ["XCA", "xi-Cassiopeiids", 148, 157, 154.3, 236.25, 42.08], ["XCA", "xi-Cassiopeiids", null, null, 156.4, 234.9, 41.14], ["XCA", "xi-Cassiopeiids", 153.7, 159.68, 155.86, 236.91, 41.89], ["XCA", "xi-Cassiopeiids", 145, 151, 148.8, 237.5, 41], ["KAP", "kappa-Perseids", null, null, 137.6, 277.75, 27.55], ["FAQ", "15-Aquariids", 103, 120, 113, 206.97, 13.38], ["KPC", "kappa-Cassiopeiids", 114, 122, 119, 286.2, 52.61], ["FSA", "47-Andromedids", 131, 146, 139, 256.81, 27], ["DPE", "delta-Perseids", 159, 177, 168, 258.55, 25.79], ["APE", "alpha-Perseids", 166, 178, 171, 250.33, 29.74], ["OCP", "October gamma-Camelopardalids", 189, 196, 191, 246.99, 50.57], ["OCP", "October gamma-Camelopardalids", 185, 195, 189, 239.19, 47.06], ["OCP", "October gamma-Camelopardalids", 180, 200, 188.5, 236.1, 48.7], ["TSM", "27-Monocerotids", 215, 229, 221, 260.34, -26.55], ["TSM", "27-Monocerotids", 225, 229, 227, 258.48, -25.41], ["TSM", "27-Monocerotids", 211.55, 236.74, 223.14, 260.22, -26.61], ["TSM", "27-Monocerotids", 215, 238, 224.8, 259.4, -25.9], ["MCB", "beta-Canis Majorids", 233, 242, 237, 218.78, -44.85], ["SES", "17-Sextantids", 251, 271, 262, 253.41, -17.63], ["SSX", "6-Sextantids", 251, 273, 262, 247.4, -14.47], ["BCT", "13-Comae Berenicids", 255, 275, 265, 269.36, 26.3], ["SUM", "61-Ursae Majorids", 270, 284, 275, 249.44, 32.44], ["FUM", "59-Ursae Majorids", 271, 285, 278, 236.45, 37.39], ["BCF", "5-Comae Berenicids", 271, 288, 278, 257.19, 20.23], ["BCF", "5-Comae Berenicids", 270.1, 279.86, 274.84, 255, 18.26], ["XHY", "xi-Hydrids", 278, 289, 284, 260.48, -28.82], ["XHY", "xi-Hydrids", 279, 291, 284, 261.48, -29.38], ["XHY", "xi-Hydrids", 255, 291, 269.9, 260.1, -31.8], ["TOH", "21-Herculids", 348, 353, 350, 252.83, 28.82], ["TLM", "32-Leonis Minorids", 239, 252, 245, 260.15, 27.94], ["GMA", "gamma-Ursae Majorids", 246, 257, 252, 254.04, 46.22], ["GMA", "gamma-Ursae Majorids", 240.717, 249.342, 245.1, 270.84, 47.85], ["GMA", "gamma-Ursae Majorids", 250, 255, 252, 254.6, 46.9], ["FOB", "40-Comae Berenicids", 274, 289, 282, 266.9, 29.54], ["FPI", "58-Piscids", 131, 138, 134, 242.81, 7.37], ["TCV", "Canum Venaticids-Bootids", 275, 288, 282, 273.26, 38.62], ["NHE", "90-Herculids", 30, 41, 38, 222.21, 63.55], ["NHE", "90-Herculids", 25.11, 41.34, 34.95, 221.87, 60.65], ["NHE", "90-Herculids", 4, 41, 31.3, 225.4, 63], ["GCE", "Cepheids-Cassiopeiids", 135, 147, 141, 290.23, 58.82], ["THY", "33-Hydrids", 253, 271, 262, 247.2, -21.78], ["TLA", "2-Lacertids", 127, 138, 133, 224.87, 51.09], ["FNC", "59-Cygnids", 132, 146, 137, 205.21, 60.35], ["FNC", "59-Cygnids", 130, 139, 133.8, 205.2, 59.4], ["TTL", "22-Lyncids", 213, 226, 220, 247.27, 28.81], ["FCA", "50-Cancrids", 235, 255, 245, 245.49, -5.92], ["PON", "91-Piscids", 130, 144, 136, 253.03, 18.6], ["TOL", "28-Lyncids", 214, 233, 223, 249.37, 20.35], ["TOL", "28-Lyncids", 216.13, 239.02, 227.86, 248.78, 19.02], ["TOL", "28-Lyncids", 217, 233, 224.7, 248, 19.6], ["MUS", "78-Ursae Majorids", 280, 293, 286, 235.49, 56.51], ["TTS", "theta2-Sagittariids", 49, 54, 53, 243.24, -12.34], ["TCT", "tau-Cetids", 118, 121, 119, 259.85, -27.46], ["TCT", "tau-Cetids", 115.1, 123.5, 119.6, 259.8, -27.5], ["TCT", "tau-Cetids", 118, 121, 119.6, 259.8, -27.4], ["POS", "72-Ophiuchids", 9, 21, 15, 263.84, 33.21], ["FAU", "43-Aurigids", 204, 216, 209, 245.6, 20.86], ["ICT", "iota-Craterids", 272, 293, 282, 258.17, -15.87], ["FCR", "15-Cancrids", 222, 242, 233, 244.91, 10.45], ["ACZ", "zeta1-Cancrids", 272, 290, 282, 199.64, -2.97], ["FHR", "52-Herculids", 2, 11, 7, 231.55, 68.79], ["JAU", "January alpha-Ursae Majorids", 278, 295, 286, 210.21, 50.36], ["TBO", "12-Bootids", 292, 307, 298, 263.04, 34.61], ["FAR", "14-Aurigids", 185, 199, 194, 244.51, 7.19], ["BOT", "37-Comae Berenicids", 283, 297, 290, 251.9, 34.29], ["VCF", "4-Canum Venaticids", 263, 276, 270, 255.8, 42.65], ["NCA", "19-Canum Venaticids", 248, 260, 254, 282.37, 46.78], ["TLY", "31-Lyncids", 197, 209, 202, 277.17, 24.03], ["JOS", "January omega-Serpentids", 301, 313, 308, 290.3, 19.94], ["TOR", "35-Comae Berenicids", 283, 298, 292, 249.61, 25.79], ["TOB", "26-Comae Berenicids", 294, 305, 300, 241.37, 26.24], ["IUM", "iota-Ursae Majorids", 219, 232, 226, 252.79, 29.14], ["THD", "12-Hydrids", 239, 247, 243, 255.49, -29.98], ["THD", "12-Hydrids", 230.57, 249.73, 241.09, 247.3, -28.35], ["SLM", "7-Leonis Minorids", 253, 268, 260, 235.11, 18.21], ["SBO", "sigma-Bootids", 302, 314, 308, 254.54, 38.76], ["SUA", "73-Ursae Majorids", 299, 313, 307, 209.31, 51.07], ["PUA", "phi-Ursae Majorids", 238, 252, 246, 244.34, 36.68], ["XCS", "xi2-Capricornids", 112, 128, 120, 183.67, 8.77], ["XCS", "xi2-Capricornids", 102, 129, 118.4, 184.4, 8.6], ["XAR", "xi-Arietids", 200, 209, 205, 195.05, -4.56], ["XAR", "xi-Arietids", 203, 211, 207.2, 194, -4.7], ["LTA", "lambda-Taurids", 225, 236, 231, 187.85, -5.22], ["LTA", "lambda-Taurids", 227, 239, 232.3, 187, -5.6], ["LCT", "lambda-Cetids", 211, 218, 216, 193.26, -4.61], ["LCT", "lambda-Cetids", 209, 220, 214.4, 192.5, -4.8], ["NPS", "nu-Piscids", 180, 190, 189, 197.11, -3.52], ["NPS", "nu-Piscids", 165, 201, 183.4, 194.7, -4.2], ["STS", "s-Taurids", 218, 225, 223, 191.97, -4.75], ["STS", "s-Taurids", 202, 259, 223.5, 191.2, -4.8], ["ATS", "A2-Taurids", 232, 236, 233, 190.24, 2.44], ["ATS", "A2-Taurids", 231, 238, 234.3, 189.9, 2.5], ["TAR", "tau-Arietids", 218, 222, 220, 193.11, 2.64], ["TAR", "tau-Arietids", 219, 226, 222.7, 193.1, 2.4], ["DAT", "delta-Arietids", 213, 217, 216, 195.21, 2.42], ["DAT", "delta-Arietids", 212, 220, 216.6, 195.2, 2.3], ["NET", "November eta-Taurids", 223, 230, 227, 191.9, 2.45], ["NET", "November eta-Taurids", 226, 231, 228.8, 191.7, 2.6], ["PTS", "p-Taurids", 238, 241, 240, 188.82, 2.36], ["PTS", "p-Taurids", 234, 243, 238.6, 188.8, 2.6], ["TAT", "tau-Taurids", 241, 246, 244, 187.61, 2.55], ["TAT", "tau-Taurids", 237, 245, 241.5, 188.2, 2.6], ["ATU", "A1-Taurids", 227, 237, 231, 190.54, 2.38], ["ATU", "A1-Taurids", 229, 235, 232.2, 190.9, 2.4], ["MTA", "m-Taurids", 248, 254, 252, 188.73, -5.33], ["FTR", "f-Taurids", 225, 229, 225, 190.3, -4.62], ["FTR", "f-Taurids", 218, 228, 222.6, 190.3, -5.1], ["DZT", "December zeta-Taurids", 255, 265, 260, 186.57, -5.1], ["AOA", "August omicron-Aquariids", 132, 154, 137, 206.78, -8.71], ["AOA", "August omicron-Aquariids", 132, 167, 136.1, 206.6, -8.5], ["DRG", "December rho-Geminids", 259, 266, 262, 207.77, 10.54], ["DRG", "December rho-Geminids", 221, 273, 245.3, 209.5, 7.4], ["PCE", "phi-Cetids", 156, 172, 161, 204.42, -8.12], ["OLS", "omega-Leonids", 283, 290, 287, 209.27, -7.39], ["OLS", "omega-Leonids", 282, 298, 289.5, 208.7, -7.1], ["PHC", "phi-Cancrids", 188, 198, 190, 287.11, 8.74], ["PHC", "phi-Cancrids", 169, 226, 208.6, 284, 12.6], ["BCO", "beta-Comae Berenicids", 4, 15, 9, 175.25, 29.14], ["BCO", "beta-Comae Berenicids", 338, 27, 7.3, 175.5, 28.4], ["TAL", "22-Aquilids", null, null, 25, 265.09, 26.19], ["TAL", "22-Aquilids", 14.46, 35.99, 24.32, 260.96, 26.92], ["OAV", "68-Virginids", 15, 21, 16, 189.35, -3.97], ["OAV", "68-Virginids", 10.567, 29.497, 18.5, 186.83, -4.73], ["OAV", "68-Virginids", 10, 25, 19, 188.1, -4.4], ["OSP", "omicron-Serpentids", 15, 20, 18, 256.08, 11.08], ["RLY", "R-Lyrids", 14, 56, 32, 259.14, 70.28], ["RLY", "R-Lyrids", 30, 45, 37.4, 267.8, 71], ["APC", "April phi-Capricornids", 25, 40, 32, 276.52, -8.79], ["APC", "April phi-Capricornids", 22, 40, 30.6, 278.4, -9.3], ["AAA", "April alpha-Antliids", 25, 34, 31, 145.26, -38.93], ["GSG", "gamma-Sagittariids", 30, 33, 30, 239.65, -5.56], ["GSG", "gamma-Sagittariids", 9, 22, 15.3, 242.6, -8.7], ["EDR", "epsilon-Draconids", 37, 48, 41, 357.34, 74.06], ["EDR", "epsilon-Draconids", 32, 55, 41.5, 3.3, 72.4], ["EPS", "epsilon-Scorpiids", 46, 52, 49, 205.03, -8.58], ["OTH", "110-Herculids", null, null, 50.3, 231.28, 42.78], ["OTH", "110-Herculids", 45, 56, 51.7, 232.8, 44.8], ["MXA", "May xi-Aurigids", 42, 55, 46, 42.98, 35.27], ["JTP", "June theta-Piscids", 67, 75, 70, 289.31, 8.91], ["JMP", "June mu-Pegasids", 68, 74, 71, 285.57, 27.9], ["JMP", "June mu-Pegasids", 60, 76, 68.8, 284.7, 28.7], ["CHP", "chi-Pegasids", 69, 73, 71, 301.03, 18.72], ["CHP", "chi-Pegasids", 60, 70, 64.8, 300, 20.9], ["JEP", "June eta-Pegasids", 67, 72, 70, 291.92, 37.74], ["MCY", "mu-Cygnids", 68, 73, 72, 268.2, 42.76], ["HNJ", "June 9-Herculids", null, null, 75, 165.04, 24.97], ["FCL", "43-Camelopardalids", null, null, 75.1, 26.36, 52.46], ["MUA", "mu-Aquariids", null, null, 76, 136.74, 6.3], ["JEA", "June epsilon-Arietids", 82, 87, 85, 326.79, 9.22], ["JEA", "June epsilon-Arietids", 72, 90, 80.8, 330.3, 9.1], ["OAQ", "omicron-Aquariids", 87, 99, 93, 238.23, 7.2], ["OAQ", "omicron-Aquariids", 80, 107, 91.9, 238.1, 7.1], ["JTS", "June theta-Serpentids", 84, 93, 91, 194.59, 24.17], ["JTS", "June theta-Serpentids", 79, 95, 88.4, 194.3, 24.4], ["NUP", "nu-Ophiuchids", 86, 92, 89, 178.39, 12.22], ["JPS", "June beta-Pegasids", null, null, 96, 266.88, 29.97], ["JPS", "June beta-Pegasids", 94, 100, 96, 266.3, 30.3], ["JRD", "June rho-Draconids", null, null, 73.83, 297.58, 79.01], ["JRD", "June rho-Draconids", 100, 110, 105.5, 281.6, 78.9], ["KDP", "kappa-Delphinids", null, null, 108.5, 207.2, 24.99], ["KDP", "kappa-Delphinids", 100, 112, 106.9, 208.4, 24.8], ["BTR", "beta-Triangulids", 117, 124, 120, 280.34, 24.35], ["TAC", "tau-Capricornids", 117, 126, 121, 188.86, 2.16], ["ZCE", "zeta-Cetids", 125, 135, 129, 264.05, -3.96], ["EQA", "epsilon-Aquariids", 134, 142, 138, 173.35, 12.02], ["EQA", "epsilon-Aquariids", 134, 145, 136.7, 174.3, 11.2], ["ANP", "August nu-Perseids", null, null, 149, 273.09, 20.62], ["ANP", "August nu-Perseids", 135, 167, 150.7, 272.6, 20.7], ["APA", "August psi-Aurigids", 142, 151, 146, 308.39, 18.75], ["APA", "August psi-Aurigids", 143, 215, 170.5, 306.1, 16.5], ["OAU", "omicron-Aurigids", 145, 151, 148, 297.95, 24.64], ["OAU", "omicron-Aurigids", 135, 146, 139.7, 297.4, 24.7], ["AET", "August eta-Taurids", null, null, 147.5, 269.26, 7.58], ["ASP", "August 78-Pegasids", null, null, 156.1, 210.71, 27.79], ["IOD", "iota-Draconids", 154, 162, 157, 40.45, 67.47], ["OAN", "omicron-Andromedids", null, null, 152.8, 212.26, 41.31], ["UYL", "UY-Lyncids", 165, 174, 169, 295.36, 33.74], ["UYL", "UY-Lyncids", 164, 178, 169.3, 295, 33.6], ["ZPI", "zeta-Piscids", 165, 184, 172, 209.93, 1.25], ["ZPI", "zeta-Piscids", 158, 192, 181.1, 208.5, 1.6], ["RLM", "R-Leonis Minorids", 286, 296, 293, 204.9, 22.19], ["RLM", "R-Leonis Minorids", 291, 306, 298.3, 202.8, 21.5], ["LCM", "lambda-Canis Majorids", 279, 295, 286, 176.41, -54.58], ["LCM", "lambda-Canis Majorids", 250.495, 299.723, 273.3, 175.11, -45.93], ["IOL", "iota-Leonids", 307, 321, 317, 211.84, 6.19], ["FDC", "February delta-Cygnids", 335, 344, 339, 326.92, 67.91], ["FDC", "February delta-Cygnids", 327, 353, 338.3, 332.6, 68.1], ["CCR", "chi-Cancrids", 177, 185, 181, 300.01, 9.51], ["CCR", "chi-Cancrids", 161, 187, 176.5, 299.3, 9], ["RPI", "rho-Piscids", 171, 183, 177, 210.33, 6.85], ["RPI", "rho-Piscids", 170, 200, 183.9, 211.5, 7.1], ["OCH", "October chi-Andromedids", 187, 197, 194, 206.43, 30.76], ["LAU", "lambda-Aurigids", 195, 202, 197, 246.04, 16.57], ["XGM", "xi-Geminids", 200, 218, 206, 250.85, -10.58], ["LGM", "lambda-Geminids", 226, 234, 232, 234.06, -5.01], ["NGB", "November gamma-Bootids", 243, 248, 244, 305.49, 48.42], ["NGB", "November gamma-Bootids", 241.23, 246.99, 244.99, 307.38, 49.28], ["NGB", "November gamma-Bootids", 241, 251, 246.4, 307.4, 49.2], ["DAS", "December alpha-Sextantids", null, null, 251.7, 260.65, -10.73], ["LAP", "lambda-Piscids", 266, 270, 268, 85.23, 0.97], ["LAP", "lambda-Piscids", 226.7, 275.4, 246.7, 117.1, 17.6], ["DEG", "December epsilon-Geminids", 263, 272, 268, 188.04, 2.3], ["PGE", "phi-Geminids", null, null, 276.5, 199.77, 2.04], ["DCO", "delta-Corvids", 280, 286, 282, 270.81, -12.35], ["ATV", "April theta-Virginids", null, null, 39.3, 156.55, 1.56], ["JZB", "January zeta-Bootids", 278, 289, 282, 290.68, 22.2], ["FGV", "February gamma-Virginids", 335, 345, 338, 213.38, 1.63], ["FGV", "February gamma-Virginids", 332, 340, 337, 213.9, 1.7], ["LAL", "lambda-Leonids", 333, 344, 340, 159.24, 9.23], ["MOC", "March omicron-Cygnids", 345, 349, 345, 343.96, 66.11], ["XIP", "xi-Perseids", 120, 140, 129, 295.68, 12.56], ["XIP", "xi-Perseids", 128, 138, 133.3, 294.6, 13.6], ["FNP", "59-Perseids", null, null, 125.4, 309.03, 22.66], ["RER", "rho-Eridanids", 127, 149, 137, 264.09, -20.1], ["RER", "rho-Eridanids", 115, 150, 135.5, 263.7, -20.8], ["LAR", "lambda-Arietids", 150, 157, 155, 239.89, 11.56], ["OSD", "October 6-Draconids", null, null, 189.9, 301.06, 60.9], ["OSD", "October 6-Draconids", 200.6, 202.1, 201.2, 296.5, 60.6], ["EVE", "e-Velids", 244, 257, 252, 261.21, -59.28], ["EVE", "e-Velids", 240.961, 263.695, 251.5, 265.67, -60.54], ["JKL", "January kappa-Leonids", null, null, 287.6, 209.83, 6.19], ["JTL", "January theta-Leonids", null, null, 311.3, 210.52, 5.82], ["NMV", "Northern March gamma-Virginids", 303, 320, 339, 208.17, 6.36], ["NMV", "Northern March gamma-Virginids", 320, 348, 334.3, 208.5, 5], ["SMV", "Southern March gamma-Virginids", 337, 350, 344, 206.91, -4.87], ["SMV", "Southern March gamma-Virginids", 312, 347, 326.6, 207.9, -6], ["KCE", "kappa-Cepheids", 169, 181, 174.4, 243.33, 72.32], ["KCE", "kappa-Cepheids", 166.82, 178.67, 172.88, 267.82, 65.48], ["AAC", "April alpha-Capricornids", 17.6, 17.7, 17.65, 286.16, 6.78], ["AAC", "April alpha-Capricornids", 15, 21, 17.7, 285.6, 7], ["NED", "November Draconids", 225, 238, 232.8, 268.03, 62.85], ["POD", "psi-Draconids", 357, 22, 11.8, 96.03, 82.77], ["MID", "May iota-Draconids", 46, 75, 60.2, 136.75, 66.28], ["RPH", "rho-Phoenicids", 34, 43, 38, 308.17, -49.24], ["RPH", "rho-Phoenicids", 33, 42, 39.1, 307.5, -50.4], ["THO", "30-Ophiuchids", 5, 9, 8, 248.51, 18.74], ["OCD", "Octantids", 21, 40, 26, 252.87, -54.7], ["OPA", "omicron-Pavonids", 45, 49, 46, 246.4, -49.98], ["OPA", "omicron-Pavonids", 40, 62, 53.7, 245.56, -46.26], ["UPA", "upsilon-Pavonids", 54, 61, 54, 237.74, -44.78], ["UPA", "upsilon-Pavonids", 42, 58, 49.8, 242.9, -47.1], ["TEL", "Telescopiids", 57, 66, 63, 221.4, -31.21], ["TEL", "Telescopiids", 40, 86, 74.3, 222.2, -26.4], ["ASG", "alpha-Sagittariids", 78, 82, 78, 212.18, -19.54], ["ASG", "alpha-Sagittariids", 62, 120, 100.5, 225.4, -24.6], ["BAD", "beta-Aquilids", 80, 87, 81, 220.64, 24.96], ["APH", "alpha-Phoenicids", 97, 102, 101, 243.8, -38.21], ["ZPH", "zeta-Phoenicids", 96, 108, 105, 237.48, -51.98], ["ZPH", "zeta-Phoenicids", 94, 118, 106.9, 233.9, -51.4], ["PPH", "psi-Phoenicids", 98, 120, 111, 251.32, -53.73], ["PPH", "psi-Phoenicids", null, null, 111.4, 250.44, -53.89], ["PPH", "psi-Phoenicids", null, null, 110.6, 251.41, -53.65], ["LCA", "lambda-Caelids", 193, 196, 195, 232.92, -55.21], ["LCA", "lambda-Caelids", 175, 191, 183.7, 229.1, -56.2], ["SCO", "sigma-Columbids", 198, 203, 199, 249.98, -53.74], ["SCO", "sigma-Columbids", 190, 214, 202.1, 252.4, -53.3], ["GSE", "gamma-Sextantids", 196, 199, 199, 316.93, -20.77], ["THP", "3-Puppids", 192, 205, 200, 287.18, -53.71], ["THP", "3-Puppids", 196, 206, 201.4, 284, -53], ["ECM", "eta-Canis Majorids", 200, 206, 201, 276.7, -55.78], ["OBP", "October beta-Pyxidids", 203, 208, 207, 295.59, -51.74], ["OAP", "October alpha-Pyxidids", 206, 221, 211, 301.33, -48.74], ["OPU", "October Puppids", 208, 216, 212, 289.37, -53.78], ["OPU", "October Puppids", 206, 218, 212.7, 294.2, -51.1], ["ZAN", "zeta-Antliids", 207, 214, 212, 307.11, -42.48], ["OLV", "October lambda-Velids", 217, 222, 221, 291, -52.73], ["OLV", "October lambda-Velids", 216, 233, 226.7, 280.02, -53.55], ["NPU", "November Puppids", 220, 225, 224, 280.45, -57.49], ["NPU", "November Puppids", 218, 226, 222.4, 274.7, -59.8], ["NLV", "November lambda-Velids", 226, 237, 232, 284.88, -57.71], ["NLV", "November lambda-Velids", 227, 236, 232.4, 268.7, -61.2], ["IAD", "iota-Arids", 247, 251, 250, 13.77, -25.04], ["KVE", "kappa-Velids", 272, 286, 276, 257.77, -60.48], ["KVE", "kappa-Velids", 270, 285, 278.2, 263.2, -59.7], ["KVE", "kappa-Velids", 267, 282, 275, 260.3, -60.8], ["KVE", "kappa-Velids", 271.6, 286.1, 276.8, 259.3, -60.2], ["KVE", "kappa-Velids", null, null, 276.1, 257.12, -60.45], ["TCD", "theta-Carinids", 274, 280, 276, 282.4, -60.26], ["TCD", "theta-Carinids", 272, 281, 277.3, 278.6, -56.9], ["SXP", "6-Puppids", 275, 279, 277, 209.33, -36.97], ["NHR", "9-Herculids", 281, 285, 282, 318.25, 25.01], ["JMV", "January mu-Velids", 282, 296, 287, 268.61, -50.76], ["JMV", "January mu-Velids", 280, 297, 288.4, 269.2, -50.2], ["JMV", "January mu-Velids", null, null, 287.2, 267.91, -50.87], ["PVL", "psi-Velids", 278, 298, 288, 238.45, -53.02], ["PVL", "psi-Velids", 278, 298, 289.5, 241.1, -54.2], ["IAN", "iota-Antliids", 299, 304, 302, 239.28, -39.51], ["MBE", "March beta-Equuleids", 354, 2, 359, 325.98, 19.26], ["MBE", "March beta-Equuleids", 340, 8, 355.5, 325.7, 19.9], ["KCA", "kappa-Cancrids", null, null, 289, 208.51, -7.01], ["GLY", "gamma-Lyrids", null, null, 316.5, 336.13, 55.97], ["GLY", "gamma-Lyrids", 315.5, 316.9, 316.3, 339.3, 56.6], ["SUR", "September Ursae Majorids", null, null, 171, 344.87, 58.01], ["SUR", "September Ursae Majorids", 158, 178, 167.7, 345.1, 58.8], ["SED", "September epsilon-Draconids", 176.924, 191.09, 187, 210.02, 79.7], ["EGR", "epsilon-Gruids", 76.02, 88.26, 81.37, 239.41, -39.89], ["EGR", "epsilon-Gruids", 77, 89, 83.9, 239.7, -41.2], ["NEC", "November Cetids", null, null, 233.6, 135.57, -16.36], ["JCT", "July Cetids", null, null, 110.4, 264.58, -14.74], ["JCD", "June Cetids", null, null, 88.7, 280.08, -29.19], ["ADS", "June Aquariids", null, null, 91.7, 237.18, -7.05], ["ADS", "June Aquariids", 90, 115, 102.8, 237.1, -7.4], ["DGR", "delta-Gruids", null, null, 91.3, 231.71, -31.83], ["GSC", "gamma-Sculptorids", null, null, 86.6, 251.04, -21.42], ["SGI", "June Sagittariids", null, null, 72.8, 204.31, 2.88], ["FLO", "February Leonids", null, null, 329.6, 196.44, -1.49], ["PCS", "phi-Capricornids", null, null, 226.9, 87.81, -2.97], ["USG", "phi-Ophiuchids", null, null, 50.7, 201.17, 4.79], ["LCP", "lambda-Capricornids", null, null, 202.1, 122.31, 1.74], ["OAC", "October alpha-Camelopardalids", null, null, 213.6, 217.32, 43.23], ["CVD", "January Canum Venaticids", null, null, 304.4, 221.72, 38.79], ["CVD", "January Canum Venaticids", 293.04, 312.47, 303.12, 221.79, 38.4], ["UMS", "August Ursae Majorids", 147, 165, 155.7, 327.2, 46.6], ["CVT", "February Canum Venaticids", null, null, 331.8, 205.74, 38.87], ["PCI", "42-Piscids", null, null, 135.6, 235.86, 8.61], ["SPS", "sigma-Perseids", null, null, 182.3, 239.29, 27.67], ["TRD", "October Taurids", null, null, 192.4, 237.61, -9.59], ["DRP", "December rho-Puppids", null, null, 251.2, 243.13, -42.49], ["NUT", "nu-Taurids", null, null, 123.3, 299.33, -19.43], ["NUT", "nu-Taurids", 120, 160, 138.1, 298, -20.2], ["FCE", "56-Cetids", null, null, 163.9, 213.56, -32.28], ["FCE", "56-Cetids", 137, 200, 169.5, 214.5, -32.4], ["DEX", "December Sextantids", null, null, 268.3, 254.69, -12.1], ["DEX", "December Sextantids", 267, 270, 268, 254.5, -12], ["XIE", "xi-Eridanids", null, null, 196.1, 227.54, -27.12], ["XIE", "xi-Eridanids", 190, 209, 195.8, 227.6, -26.9], ["ILI", "iota1-Librids", null, null, 37.1, 194.53, -3.24], ["ILI", "iota1-Librids", 30, 81, 43.2, 191.9, -3.7], ["TPG", "31-Pegasids", null, null, 5.9, 335.44, 21.95], ["TPG", "31-Pegasids", 356, 14, 5.4, 335.4, 22.1], ["JSP", "July 77-Pegasids", null, null, 110, 249.28, 10.57], ["JSP", "July 77-Pegasids", 104, 115, 108.8, 249.3, 10.7], ["SCY", "63-Cygnids", null, null, 94.4, 255.15, 61.98], ["SCY", "63-Cygnids", 90, 100, 95, 255.6, 60.3], ["GPG", "gamma-Pegasids", null, null, 140.1, 229.32, 11.3], ["GPG", "gamma-Pegasids", 127, 155, 140.8, 229.8, 11.2], ["LEP", "Leporids", null, null, 169.3, 280.56, -49.44], ["KOR", "kappa-Orionids", null, null, 223.1, 225.97, -31.24], ["KOR", "kappa-Orionids", 219, 227, 222, 225.6, -30], ["ACU", "April theta-Centaurids", null, null, 21, 200.78, -23.38], ["ACU", "April theta-Centaurids", 7, 27, 19.8, 201.3, -23.4], ["ABH", "April beta-Herculids", null, null, 20.3, 223.06, 44.58], ["ABH", "April beta-Herculids", 15, 23, 19.6, 223.1, 44.6], ["CAE", "Caelids", null, null, 205.8, 210.27, -60.4], ["CAE", "Caelids", 202, 209, 205, 211.3, -60.6], ["ODS", "October delta-Sextantids", null, null, 212.1, 311.51, -10.98], ["ODS", "October delta-Sextantids", 208.77, 213.91, 211.61, 311.47, -10.85], ["ODS", "October delta-Sextantids", 208, 213, 211.8, 312.2, -10.7], ["PSR", "phi-Serpentids", null, null, 25.1, 211.69, 34.29], ["PSR", "phi-Serpentids", 23, 27, 25, 211.7, 34.2], ["TER", "tau4-Eridanids", null, null, 169, 229.26, -40.91], ["TER", "tau4-Eridanids", 166, 184, 171.7, 229.3, -40.8], ["DHE", "delta-Herculids", null, null, 19.5, 232.08, 46.26], ["DHE", "delta-Herculids", 16, 24, 20.4, 231.7, 46.3], ["DMD", "December mu-Draconids", null, null, 277.9, 315.14, 79.85], ["DTP", "December theta-Pyxidids", null, null, 249.6, 261.49, -39.07], ["OEV", "October eta-Virginids", null, null, 211.5, 332.96, -6.24], ["OEV", "October eta-Virginids", 200, 217, 211.9, 332.9, -6.2], ["TSC", "tau-Sculptorids", null, null, 85, 282.48, -33.28], ["TSC", "tau-Sculptorids", 80, 96, 86, 283.2, -33.8], ["BEL", "beta-Leonids", null, null, 218.8, 313.6, 15.6], ["BEL", "beta-Leonids", 215, 226, 220.1, 313.9, 15.9], ["OPE", "omicron-Perseids", null, null, 198.1, 220.68, 11.93], ["OPE", "omicron-Perseids", 193, 196, 194.6, 221, 11.6], ["SZE", "September zeta-Eridanids", null, null, 172.5, 230.77, -25.01], ["SZE", "September zeta-Eridanids", 150, 204, 171.2, 231.1, -25.1], ["MBA", "May beta-Aquariids", null, null, 74.3, 250.3, 10.82], ["MBA", "May beta-Aquariids", 70, 79, 75.4, 250.4, 10.6], ["BEC", "beta-Carinids", null, null, 170.2, 55.62, -72.31], ["BEC", "beta-Carinids", 139, 185, 164.4, 56.3, -78.2], ["AST", "alpha-Sculptorids", null, null, 74.5, 288.33, -33.56], ["AST", "alpha-Sculptorids", 62, 75, 68.8, 288.8, -31], ["ZPA", "zeta-Pavonids", null, null, 1.1, 272.58, -48.36], ["ZPA", "zeta-Pavonids", 1, 2, 1.4, 272.9, -48.1], ["ZPA", "zeta-Pavonids", 0.61, 1.71, 1.48, 273.3, -47.3], ["ZPA", "zeta-Pavonids", 0.21, 1.84, 1.2, 273.3, -47.7], ["PCY", "psi-Cygnids", null, null, 53.8, 276.79, 71.98], ["PCY", "psi-Cygnids", 39.24, 61.51, 48.68, 278.1, 70.44], ["PCY", "psi-Cygnids", 38, 60, 51.7, 278.9, 70.9], ["ATD", "August tau-Draconids", null, null, 138.3, 276.69, 78.07], ["EMO", "epsilon-Monocerotids", null, null, 158.7, 297.09, -21.33], ["EMO", "epsilon-Monocerotids", 150, 204, 171.2, 295.6, -21.7], ["EVO", "eta-Volantids", null, null, 197.9, 29.44, -73.72], ["FPB", "February phi-Bootids", null, null, 312.6, 263.51, 57.74], ["MTB", "March 12-Bootids", null, null, 344.1, 215.21, 37.04], ["MTB", "March 12-Bootids", 334, 356, 346.8, 214.9, 36.8], ["JXS", "June xi1-Sagittariids", null, null, 93, 189.99, 5.03], ["JXS", "June xi1-Sagittariids", 90, 95, 92.3, 190.7, 4.6], ["SSR", "16-Scorpiids", null, null, 2.2, 239.78, 13.61], ["SSR", "16-Scorpiids", 353.58, 17.06, 5.35, 240.31, 12.24], ["TLR", "12-Lacertids", null, null, 79.1, 282.08, 45.49], ["JSG", "June 66-Pegasids", null, null, 82.1, 274.26, 15.76], ["JES", "June epsilon-Serpentids", null, null, 87.9, 147.91, 24.35], ["JES", "June epsilon-Serpentids", 84, 122, 107.8, 120.8, 43.2], ["ECB", "epsilon-Coronae Borealids", null, null, 107.4, 121.23, 45.05], ["FPE", "52-Pegasids", null, null, 96.7, 254.6, 16.38], ["FPE", "52-Pegasids", 95, 98, 95.9, 254.8, 16.3], ["PSQ", "psi3-Aquariids", null, null, 120.5, 223.28, -5.99], ["PSQ", "psi3-Aquariids", 106, 121, 113.8, 223.7, -5.5], ["UCA", "upsilon1-Cassiopeiids", null, null, 124.9, 275.04, 49.36], ["UCA", "upsilon1-Cassiopeiids", 122, 126, 124.9, 275.7, 48.9], ["JPG", "July eta-Pegasids", null, null, 128.1, 228.73, 38.34], ["JPG", "July eta-Pegasids", 126, 133, 128.6, 228.8, 38], ["DCD", "delta-Cepheids", null, null, 122.9, 258.6, 55.09], ["ETR", "epsilon-Triangulids", null, null, 137.6, 260.4, 21.02], ["ETR", "epsilon-Triangulids", 135, 140, 137.5, 260.4, 21.1], ["OMI", "omicron-Cetids", null, null, 152.8, 242.54, -20.84], ["OMI", "omicron-Cetids", 151, 158, 153, 242.3, -20.1], ["PXS", "September xi-Perseids", null, null, 174.8, 250.68, 17], ["PXS", "September xi-Perseids", 170, 181, 175.2, 250.5, 17.1], ["TEI", "tau9-Eridanids", null, null, 192.3, 222.16, -38.78], ["TEI", "tau9-Eridanids", 181, 200, 189.9, 222.3, -39.1], ["ROR", "rho-Orionids", null, null, 185.3, 252.78, -18.87], ["ROR", "rho-Orionids", 184, 190, 186.2, 253, -18.8], ["OEA", "October epsilon-Aurigids", null, null, 207.7, 229.73, 22.58], ["OEA", "October epsilon-Aurigids", 206, 210, 207.4, 229.1, 22.3], ["ATI", "alpha-Taurids", null, null, 203.3, 229.6, -7.2], ["YDR", "Y-Draconids", null, null, 206.3, 264.86, 57.14], ["YDR", "Y-Draconids", 194, 201, 196.9, 257.5, 55.6], ["TLE", "theta-Leonids", null, null, 218.7, 303.32, 6.11], ["TLE", "theta-Leonids", 215, 225, 220.6, 302.1, 8.3], ["PLE", "phi-Leonids", null, null, 232.5, 301.95, -7.08], ["PLE", "phi-Leonids", 220, 240, 230.5, 302.5, -6.9], ["NMD", "November mu-Draconids", null, null, 227.3, 358.94, 76.73], ["NBP", "November beta-Pyxidids", null, null, 240.8, 263.49, -51.5], ["NBP", "November beta-Pyxidids", 238.52, 259.99, 245.31, 263.68, -50.33], ["DEV", "December epsilon-Virginids", null, null, 277.6, 275.45, 16.88], ["DEV", "December epsilon-Virginids", 270, 280, 277.2, 275.6, 16.4], ["ACV", "alpha-Corvids", null, null, 283.4, 273.68, -25.24], ["ACV", "alpha-Corvids", 270, 295, 282.3, 274.2, -25.2], ["DZB", "December zeta-Bootids", null, null, 279.7, 295.37, 29.55], ["DZB", "December zeta-Bootids", 266, 306, 282.3, 293.3, 29.1], ["SCV", "6-Corvids", null, null, 296.4, 262.24, -26.34], ["SCV", "6-Corvids", 291, 299, 295.9, 262.4, -27.1], ["ESU", "eta-Scutids", null, null, 335.1, 308.79, 15.39], ["FSL", "February sigma-Leonids", null, null, 337, 194.14, 2.38], ["MCN", "March Centaurids", null, null, 352.1, 233.82, -15.43], ["MCN", "March Centaurids", 346, 360, 352, 233.7, -15.5], ["JMD", "June mu-Draconids", null, null, 82.4, 143.98, 75.61], ["JMD", "June mu-Draconids", 90.11, 100.34, 96.34, 129.38, 75.52], ["OAB", "October alpha-Comae Berenicids", 210, 233, 221.8, 333.8, 26.8], ["OTA", "130-Taurids", null, null, 179.3, 267.35, -5.5], ["OUR", "October alpha-Ursae Minorids", null, null, 215.3, 227.77, 63.95], ["OUR", "October alpha-Ursae Minorids", 214, 216, 214.9, 227.7, 63.3], ["SGP", "September gamma-Piscids", null, null, 166.9, 186.85, 6.73], ["EMC", "epsilon-Microscopiids", null, null, 76.2, 235.29, -17.75], ["EMC", "epsilon-Microscopiids", 45, 90, 71.3, 235, -16.4], ["BBO", "beta-Bootids", null, null, 289.7, 274.61, 59.47], ["BBO", "beta-Bootids", 278.59, 289.81, 285.03, 275.89, 55.14], ["BBO", "beta-Bootids", 289, 298, 292.4, 271.6, 60.9], ["DCT", "delta-Cetids", null, null, 202.1, 194.42, -13.2], ["OAT", "October alpha-Triangulids", null, null, 206.9, 191.19, 15.19], ["OCO", "omicron-Columbids", null, null, 198.3, 236.02, -54.66], ["OCO", "omicron-Columbids", 189, 210, 200.8, 241.3, -54.6], ["MXD", "March xi-Draconids", null, null, 342.1, 300.6, 80.98], ["ETD", "eta-Draconids", null, null, 339.5, 221.37, 77.07], ["ETD", "eta-Draconids", 336, 346, 339.4, 230, 76], ["MCE", "mu-Cepheids", null, null, 132.3, 224.82, 66.43], ["XXL", "xi2-Librids", 247, 262, 253.3, 329.6, 5.1], ["SEC", "September epsilon-Columbids", null, null, 183.1, 254.54, -61.42], ["SEC", "September epsilon-Columbids", 174, 184, 180.1, 259.9, -63.1], ["BTC", "beta2-Cygnids", null, null, 40.7, 260.44, 51.19], ["TVU", "21-Vulpeculids", null, null, 43.4, 272.72, 48.19], ["BCY", "beta-Cygnids", null, null, 26.2, 273.32, 49.07], ["AGE", "alpha-Geminids", null, null, 261.9, 207.81, 8.2], ["ATH", "April 21-Herculids", null, null, 39.1, 204.64, 29.48], ["OVI", "omicron-Virginids", null, null, 202.5, 332.43, 9.58], ["OVI", "omicron-Virginids", 200, 208, 202.6, 333.3, 10], ["TAG", "theta-Aurigids", null, null, 154.7, 295.47, 10.86], ["TAG", "theta-Aurigids", 150, 169, 157.9, 295.4, 10.9], ["ICN", "iota-Centaurids", null, null, 301.1, 272.14, -28.38], ["ICN", "iota-Centaurids", 296, 305, 299.5, 271.9, -28], ["XSC", "xi-Scorpiids", null, null, 50.6, 187.47, 8.74], ["JLC", "July lambda-Capricornids", null, null, 124.7, 203.57, 3.81], ["PPE", "August phi-Pegasids", null, null, 137, 228.44, 20.18], ["PPE", "August phi-Pegasids", 130, 146, 138.2, 229.2, 19.4], ["FBO", "15-Bootids", null, null, 30.9, 175.85, 23.04], ["FBO", "15-Bootids", 30.7, 31.3, 31.1, 175.9, 23.2], ["EAN", "eta-Andromedids", null, null, 181.9, 198.13, 15.15], ["EAN", "eta-Andromedids", 164, 184, 175.2, 200.1, 14.4], ["OMH", "October mu-Hydrids", 191, 209, 201.5, 325.3, -31.5], ["AAQ", "Alpha-Aquariids", null, null, 213.1, 117.91, 13.79], ["FHY", "February Hydrids", 321.34, 327.13, 324.3, 161.57, -17.83], ["OCR", "omega-Carinids", null, null, 290.79, 295.38, -68.35], ["GPA", "gamma-Piscis Austrinids", 54.4, 56.6, 55.4, 275.56, -21.44], ["SPH", "sigma-Phoenicids", 54.6, 56.1, 55.4, 273.69, -44.89], ["CPH", "chi-Phoenicids", 78.9, 80, 79.6, 292.25, -51.32], ["MED", "May epsilon-Draconids", 60.1432, 71.8569, 64.8386, 333.14, 79.1], ["FTD", "42-Draconids", null, null, 101, 247.04, 87.42], ["SCP", "17-Capricornids", 103.39, 138.58, 120.82, 188.14, -2.89], ["OSG", "omega-Sagittariids", 100.54, 139.54, 117.212, 177.1, -5.54], ["SUT", "September upsilon-Taurids", null, null, 179.15, 249.21, 2.43], ["GCR", "gamma-Crucids", 322.7, 326.6, 323.9, 255.09, -45.41], ["JAS", "January psi-Scorpiids", null, null, 294.6, 308.84, 10.83], ["JAS", "January psi-Scorpiids", null, null, 297.4, 308.1, 8.95], ["DIU", "December iota-Ursae Majorids", null, null, 255.7, 227.24, 30.63], ["DIU", "December iota-Ursae Majorids", null, null, 254.6, 225.06, 29.38], ["DIU", "December iota-Ursae Majorids", null, null, 255.8, 223.51, 32.01], ["MZE", "March zeta-Cygnids", null, null, 2.6, 331.31, 43.27], ["AKC", "April kappa-Cygnids", null, null, 14.9, 298.7, 75.73], ["CAQ", "chi-Aquilids", null, null, 359.5, 298.05, 34.26], ["TDE", "13-Delphinids", null, null, 18.4, 295.69, 22.81], ["TVL", "35-Vulpeculids", null, null, 22.4, 312.92, 38.74], ["AZC", "April zeta-Cygnids", null, null, 21.5, 314.96, 44.18], ["SPG", "sigma-Pegasids", null, null, 32.5, 316, 15.59], ["TPS", "2-Pegasids", null, null, 39.2, 294.26, 33.84], ["MKQ", "May kappa-Aquariids", null, null, 57.4, 280.62, 3.95], ["EPO", "epsilon-Ophiuchids", null, null, 44.3, 198.15, 14.41], ["EOC", "eta1-Coronae Australids", null, null, 75.9, 205.86, -21.69], ["JER", "June eta-Eridanids", null, null, 89.3, 308.29, -30.32], ["NAT", "nu-Arietids", null, null, 95.7, 306.91, 8.92], ["FOR", "Fornacids", null, null, 116.1, 265.67, -42.9], ["FOR", "Fornacids", 109.8, 129.2, 119.2, 267.3, -42.7], ["FOR", "Fornacids", 115.1, 123, 118.7, 267.4, -43.2], ["ESC", "eta-Sculptorids", null, null, 114.7, 237.25, -34.45], ["TPE", "July theta-Perseids", null, null, 110.8, 305.19, 30.21], ["JOP", "July omicron-Pavonids", null, null, 111.8, 179.99, -52.83], ["SCE", "77-Cetids", null, null, 128.4, 264.73, -20.12], ["IHD", "iota-Hydrusids", null, null, 122.9, 179.58, -72.96], ["AUA", "August Aquariids", null, null, 132.9, 186.32, 16.02], ["GGR", "gamma-Gruids", null, null, 140.8, 176.08, -21.5], ["JAC", "July alpha-Camelopardalids", null, null, 127.2, 320.48, 49.3], ["AGP", "August gamma-Pegasids", null, null, 130.2, 237.51, 10.62], ["PIC", "pi-Cassiopeids", null, null, 152.9, 235.4, 41.36], ["SFO", "sigma-Fornacids", null, null, 150.2, 255.3, -47.71], ["ANT", "August nu-Taurids", null, null, 144.2, 276.6, -13.29], ["ANE", "August nu-Eridanids", null, null, 150.4, 276.27, -23.53], ["NCQ", "Northern chi-Aquariids", null, null, 150.7, 206.79, 5.01], ["OOE", "omicron1-Eridanids", null, null, 167.3, 248.94, -22.18], ["SEE", "17-Eridanids", null, null, 166.5, 239.32, -23.1], ["CTS", "September tau-Cetids", null, null, 185.1, 189.64, -25.2], ["EOR", "eta-Orionids", null, null, 196.5, 240.55, -24.21], ["FLM", "43-Leonis Minorids", null, null, 225.7, 286.42, 20.49], ["NCB", "November Comae Berenicids", null, null, 238.5, 294.7, 19.58], ["EMA", "epsilon-Canis Majorids", null, null, 228.1, 241.77, -53.2], ["EPX", "epsilon-Sextantids", null, null, 253.1, 267.87, -18.31], ["NAC", "November alpha-Corvids", null, null, 246.2, 285.89, -19.99], ["DOH", "December omega-Hydrids", null, null, 273.4, 222.93, -13.43], ["JED", "January eta-Draconids", null, null, 287.6, 252.9, 75.6], ["XLU", "xi2-Lupids", null, null, 308.7, 296.5, -13.78], ["XLU", "xi2-Lupids", 301, 318, 311.5, 296.1, -13.6], ["FAC", "February alpha-Corvids", null, null, 326.8, 222.88, -21.63], ["FBI", "January 15-Bootids", null, null, 300.8, 269.75, 22.97], ["APO", "Apodids", null, null, 311.3, 317.19, -52.58], ["UPV", "upsilon-Virginids", null, null, 343.4, 229.07, 9.39], ["GAD", "gamma-Draconids", 14, 15.5, 15.04, 270, 77], ["GAD", "gamma-Draconids", null, null, 15.2, 269.33, 76.96], ["AQI", "Aquilids", 93.334, 92.955, 92.85, 210.95, 11.83], ["UPI", "upsilon-Piscids", 106.515, 107.294, 107.03, 282.31, 18.11], ["SJA", "Southern July xi-Arietids", 114.601, 115.359, 114.87, 282.94, -4.26], ["SGC", "sigma1-Cancrids", 202.507, 203.259, 202.7, 282.76, 13.66], ["NXE", "November xi-Eridanids", 241.615, 242.184, 241.88, 180.7, -24.46], ["NFL", "95-Leonids", 246.551, 247.342, 247.07, 287.35, 12.21], ["NEV", "November eta-Virginids", 245.597, 246.488, 245.9, 295.68, -4.17], ["MLT", "24-Leonis Minorids", 258.65, 259.184, 258.88, 244.96, 16.09], ["LAV", "December lambda-Velids", 258.697, 259.383, 259.11, 254.64, -53.77], ["LAV", "December lambda-Velids", 249.67, 264.25, 257.86, 256.39, -51.02], ["DUM", "delta-Ursae Minorids", 267.75, 268.102, 267.95, 194.98, 69.71], ["LAD", "December alpha-Lyncids", 278.618, 279.275, 278.92, 213.34, 17.32], ["UMN", "Northern December omega-Ursae Majorids", 273.545, 274.4, 273.97, 231.52, 32.24], ["FFH", "44-Hydrids", 273.526, 274.45, 273.98, 260.55, -31.24], ["HTV", "110-Virginids", 292.509, 293.436, 293.06, 290.63, 17.31], ["FFL", "55-Leonids", 317.553, 318.398, 317.98, 206.46, -6.97], ["SOV", "61-Virginids", 311.616, 312.345, 312.07, 253.2, -9.46], ["ESL", "87-Leonids", 327.638, 328.403, 328.08, 208.05, -6.53], ["JTT", "June theta2-Sagittariids", 79, 83, 80.5, 218.62, -12.87], ["ARD", "Arids", null, null, 185.27, 80.02, -34.48], ["OZP", "October zeta-Perseids", null, null, 211.36, 211.88, 13.19], ["TCS", "32-Cassiopeiids", 101, 109, 105.1, 303.93, 52.75], ["TCS", "32-Cassiopeiids", 104.77, 106.89, 105.58, 305.3, 53.95], ["PIE", "pi-Perseids", 154, 160, 157.3, 256.24, 23.14], ["JOM", "July omega-Piscids", 120, 133, 128, 236.49, 7.54], ["AGA", "August gamma-Camelopardalids", 140, 143, 140.8, 289.43, 50.95], ["AMP", "August mu-Perseids", 145, 164, 155.8, 273.93, 24.44], ["COH", "chi1-Hydrids", 287, 312, 300.3, 235.52, -30.89], ["JEG", "June epsilon-Gruids", 70, 76, 74.2, 244.56, -37.67], ["ETM", "eta-Microscopiids", 67, 84, 75.9, 230.05, -24.78], ["IFO", "iota2-Fornacids", 85, 89, 86.8, 299.26, -42.05], ["JKV", "July kappa-Velids", 107, 112, 109.5, 70.47, -64.23], ["NLI", "Northern Librids", 265, 293, 279.5, 328.93, 5.58], ["SLI", "Southern Librids", 240, 299, 276.5, 322.5, -6.53], ["OXP", "October xi-Perseids", 196, 208, 201.7, 223.11, 15.91], ["GAC", "October gamma-Cepheids", 191, 193, 192.2, 234.7, 65.82], ["NSB", "November sigma-Bootids", 229, 237, 233, 330.41, 43.58], ["TOD", "23-Ophiuchids", 272, 281, 276.5, 334.26, 16.61], ["DPU", "December psi-Ursae Majorids", 256, 263, 260.3, 248.97, 34.04], ["FBC", "February beta-Comae Berenicids", 313, 317, 314.5, 230.2, 29.78], ["GAE", "September gamma-Eridanids", 160, 165, 163, 253.67, -36.83], ["TSX", "25-Sextantids", 210, 221, 215.9, 301.93, -12.95], ["CVI", "chi-Virginids", 261, 284, 271.6, 273.11, -7.55], ["DPV", "December psi-Velids", 253, 266, 260, 257.67, -51.27], ["PYX", "Pyxidids", 275, 280, 277.5, 241.24, -48.31], ["NOR", "Normids", 305, 322, 314.5, 290.59, -33.68], ["TTR", "theta-Trianguli Australids", 330, 337, 331.9, 285.23, -44.22], ["FOD", "14-Orionids", 201, 263, 222.2, 214.79, -15.87], ["DCN", "delta1-Canis Minorids", 282, 303, 293.2, 179.09, -21.96], ["DCN", "delta1-Canis Minorids", 283.6, 302.7, 292.5, 179.4, -20.9], ["LTM", "10-Leonis Minorids", 274, 280, 277.3, 216.63, 20.57], ["JGC", "January gamma-Camelopardalids", 300, 346, 309.2, 134.04, 51.54], ["OEC", "October epsilon-Carinids", 196, 205, 200.9, 328.6, -78.86], ["OEC", "October epsilon-Carinids", 197, 204, 201, 315.12, -78.87], ["VAC", "November A-Carinids", 240, 259, 247.5, 239.38, -74.45], ["DDO", "delta-Doradids", 323, 338, 331.2, 93.82, -87.31], ["FHL", "February Herculids", 317, 328, 322.2, 321.53, 36.7], ["SSH", "77-Herculids", 350, 360, 355.9, 256.74, 70.83], ["IVO", "iota-Volantids", 145, 162, 152.8, 85.81, -82.29], ["RDR", "rho-Draconids", 69, 76, 73.8, 297.61, 79.01], ["OGE", "omega-Geminids", 280, 288, 284.2, 179.66, 3.9], ["DAN", "December alpha-Antliids", 269, 280, 273.3, 258.75, -37.17], ["SOS", "September 72-Ophiuchids", 170, 180, 173.1, 99.05, 34.63], ["JMH", "January mu-Hydrids", 270, 310, 285.8, 241.57, -26.65], ["RHC", "rho-Centaurid", 286, 310, 297.8, 269.84, -47.95], ["PSI", "psi1-Piscids", 44, 67, 55.5, 328.05, 13.68], ["TFE", "35-Eridanids", 189, 193, 190.8, 229.06, -22.8], ["TZA", "20-Aquariids", 107, 111, 108.7, 216.27, 12.49], ["JZL", "January zeta-Leonids", 280, 282, 281.2, 227.33, 13.51], ["ZEV", "zeta-Virginids", 239, 260, 252.2, 310.3, 8.34], ["JLG", "January lambda-Geminids", null, null, 286.927, 181.88, -8.91], ["MAR", "mu-Arietids", null, null, 214.93, 188.93, 4.42], ["SCD", "64-Cetids", null, null, 212.036, 181.3, -5.12], ["RTU", "rho-Taurids", null, null, 255.44, 173.7, -7.84], ["XRO", "xi-Orionids", null, null, 207.145, 245.66, -7.74], ["AFO", "alpha-Fornacids", null, null, 292.963, 104.4, -42.96], ["ULI", "upsilon-Librids", null, null, 53.482, 183.27, -7.43], ["MSA", "mu-Sagittariids", null, null, 80.3, 189.81, 2.48], ["MCD", "mu-Cetids", null, null, 230.782, 171.44, -7.27], ["LDM", "May delta-Librids", null, null, 48.947, 177.53, 6.91], ["CUA", "chi-Aurigids", null, null, 289.203, 159.04, 8.34], ["FLN", "51-Leonids", null, null, 343.032, 170.36, 8.26], ["FDR", "53-Draconids", null, null, 149.521, 173.26, 76.28], ["OMP", "omicron-Piscids", 10, 23, 14.4, 14.73, -3.7], ["OES", "62-Sagittariids", 285, 312, 296.8, 1.07, -9.82], ["FOS", "58-Ophiuchids", 267, 281, 274.4, 352.74, 4.91], ["GAG", "gamma-Geminids", 99, 144, 115.8, 343.28, -8.25], ["SFG", "74-Geminids", 99, 135, 139.7, 335.24, -5.23], ["", "M2023-D1", 282.4, 282.85, 282.66, 282.2, 40.7], ["", "M2023-D2", 295.5, 298.9, 296.3, 247.1, 73.7], ["", "M2023-F1", 237.64, 241.35, 239.24, 251.54, 45.24], ["", "M2023-F2", 56.32, 78.86, 67.3, 249.73, 25.91], ["", "M2023-F4", 274.58, 278.61, 277.01, 223.42, 42.79], ["", "M2023-F5", 260.49, 269.86, 265.1, 252.55, 12.74], ["", "M2023-K1", 53.93, 54.8, 54.54, 252.8, 37.4], ["", "M2023-O1", 23.86, 28.53, 25.8, 245.3, 54.1], ["", "M2023-U1", null, null, 199.2, 325.81, -31.33], ["", "M2023-U2", null, null, 215.8, 240.62, -16.5], ["", "M2023-U2", 215, 222.3, 220.1, 239.67, -16.16], ["", "M2023-U3", null, null, 175.2, 314.78, -59.94], ["", "M2023-U4", null, null, 156.7, 340.14, -51.74], ["", "M2023-U5", null, null, 4.9, 323.55, 19.27], ["", "M2023-U7", null, null, 26.3, 216.94, 38.65], ["", "M2023-U8", null, null, 33.7, 227.85, -37.06], ["", "M2023-Y1", 259.7, 260.4, 160, 88.3, -37.8], ["", "M2024-H1", 37.71, 37.85, 37.78, 213.9, 70.3], ["", "M2024-H1", 37, 39, 37.8, 214.72, 70.66], ["", "M2024-N1", 100.02, 103.98, 102.78, 281.64, -51.72], ["", "M2024-N1", 99.7, 103.8, 102.7, 281.5, -51.7], ["", "M2024-P1", 131.3, 143.5, 139, 166.9, 7.6], ["", "M2024-S1", 181, 182.6, 181.9, 296.19, 75.8], ["", "M2024-S1", 176, 187, 181.4, 296.07, 76.56], ["", "M2024-U1", 213.4, 213.9, 213.6, 86.08, 58.51], ["", "M2024-Y1", 161.1, 163, 162.1, 259.19, 57.37], ["", "M2025-B1", 183.3, 263.1, 217.7, 124.4, 17.3], ["", "M2025-B1", 209.5, 224, 217.2, 128.3, 37.9], ["", "M2025-F1", 357.5, 3, 359, 138.99, -55.49], ["", "M2025-K1", 61, 63.5, 62.3, 229.94, -62.86], ["", "M2025-L1", 68.4, 73, 69.6, 95.91, 51.69], ["", "M2025-L2", 68, 73, 71.5, 126.98, 15.98], ["", "M2025-O1", 85, 99, 92.2, 232.71, 23.67], ["", "M2025-O2", 82, 91, 85.2, 219.13, -47.35], ["", "M2025-P1", 122, 131, 125.6, 253.31, -30.83], ["", "M2025-Q1", 152.3, 153.9, 153.5, 254.78, -6.04], ["", "M2025-S1", 170, 176, 172.9, 141.18, 27.37], ["", "M2025-S2", 166.9, 188.4, 181.3, 163.59, -71.48], ["", "M2025-U1", 208.2, 215, 209.6, 154.21, 10.84], ["", "M2025-S3", 104, 107, 106, 281.71, 14.47], ["", "M2025-Y1", 260.7, 261.1, 260.9, 253.44, 67.66], ["", "M2025-Y1", 256.2, 262.9, 260.9, 253.2, 65.3], ["", "M2026-A1", 0.2, 19.7, 11.8, 202.3, -7.8], ["", "M2026-A1", 7.2, 17.6, 15, 201.5, -8.3], ["", "M2026-A1", 359.2, 17.4, 15.4, 202.5, -7.7], ["", "M2026-A1", 7.2, 18.3, 10.2, 202.5, -7.2], ["", "M2026-D1", 331, 338, 333.5, 186.15, 1.02], ["", "M2026-E1", 328, 334, 330, 70.05, -74.6], ["", "M2026-P1", 111.1, 117.8, 114.5, 150.3, -21.3], ["", "M2026-P1", 111.6, 115.5, 114.5, 151, -20.8], ["", "M2026-R1", 112.1, 118.8, 115.4, 271.87, -31.11], ["", "M2026-R1", 112.1, 118.9, 115.6, 272, -30.5], ["", "M2026-S1", 161.5, 168.5, 165, 286.66, 46.02], ["", "M2026-S1", 161.2, 171, 165.6, 285.8, 45.9], ["", "M2026-S2", 108, 112, 110, 291.24, -48.17], ["", "M2026-U1", 199, 201.4, 200.3, 155.9, 5.2], ["", "M2026-V1", 220.1, 223.4, 222, 253.19, 72.94], ["", "M2026-W1", 224.1, 228.8, 226.1, 264.3, 71.6], ["", "M2026-Y1", 7, 10, 8.5, 283.8, -21.4], ["", "M2026-Y2", 35, 49, 42.3, 287, -35.8], ["", "M2026-Y3", 41, 52, 48.7, 245.6, -46.7], ["", "M2026-Y4", 32, 39, 35.4, 209.9, 5.5], ["", "M2026-Y5", 42, 45, 43.4, 305.2, 43.8], ["", "M2026-Y6", 257.4, 266.3, 266, 79.81, 21.04], ["", "M2026-Y7", 228.3, 233.3, 230.9, 196.4, -64.7], ["", "M2026-Y7", 228.3, 233.3, 230.9, 195, -64.4], ["", "M2026-Y8", 260.7, 264.7, 263.1, 296, -34.4], ["", "M2026-Y8", 260.7, 264.7, 263.1, 296, -35.1], ["", "M2026-Y9", 107.8, 111.8, 110.3, 239.2, 54.8], ["", "M2026-Y9", 107.8, 111.8, 110.3, 238.8, 54.9], ["", "M2026-Y10", 169, 173, 170.9, 202.4, 55.9], ["", "M2026-Y10", 169, 173, 170.9, 202.9, 56.3], ["", "M2026-Y11", 6.8, 10.8, 8.5, 283.9, -21.3], ["", "M2026-Y11", 6.8, 10.8, 8.5, 283.9, -21.3], ["", "M2026-Y12", 229.9, 232.9, 231.5, 218.3, -10.5], ["", "M2026-Y12", 229.9, 232.9, 231.5, 218.9, -10.4], ["", "M2026-Y13", 186.69, 186.9, 186.8, 275.98, 38.08]] };

// web/showers.mjs
var rad = Math.PI / 180;
var wrap = (a) => (a % 360 + 360) % 360;
function solarLongitude(seconds) {
  const t = (seconds / 86400 + 24405875e-1 - 2451545) / 36525;
  const m = (357.52911 + 35999.05029 * t - 1537e-7 * t * t) * rad;
  const c = (1.914602 - 4817e-6 * t - 14e-6 * t * t) * Math.sin(m) + (0.019993 - 101e-6 * t) * Math.sin(2 * m) + 289e-6 * Math.sin(3 * m);
  return wrap(280.46646 + 36000.76983 * t + 3032e-7 * t * t + c - 569e-5 - 478e-5 * Math.sin((125.04 - 1934.136 * t) * rad));
}
function active(rows, sun) {
  const groups = /* @__PURE__ */ new Map();
  for (const [code, name, start, end, peak, lon, lat] of rows) {
    const visible = start != null && end != null ? wrap(sun - start) <= wrap(end - start) : peak != null && Math.abs(wrap(sun - peak + 180) - 180) <= 5;
    if (!visible) continue;
    if (!groups.has(code)) groups.set(code, { code, name, x: 0, y: 0, sum: 0, n: 0 });
    const g = groups.get(code);
    g.x += Math.cos(lon * rad);
    g.y += Math.sin(lon * rad);
    g.sum += lat;
    g.n++;
  }
  return Array.from(groups.values(), (g) => ({ code: g.code, name: g.name, lon: wrap(Math.atan2(g.y, g.x) / rad), lat: g.sum / g.n }));
}
function hammer(lon, lat) {
  const a = -(wrap(lon - 270 + 180) - 180) * rad / 2, p = lat * rad;
  const k = 0.5 / Math.sqrt(1 + Math.cos(p) * Math.cos(a));
  return [0.5 + k * Math.cos(p) * Math.sin(a), 0.5 + k * Math.sin(p)];
}
function showerOverlay(plot, catalogue) {
  const mode = document.getElementById("showerMode"), info = document.getElementById("showerInfo");
  const layer = document.createElement("canvas");
  layer.style.cssText = "position:absolute;inset:0;pointer-events:none";
  layer.setAttribute("aria-hidden", "true");
  plot.canvas.after(layer);
  let points = [], time;
  function paint() {
    layer.hidden = mode.value === "off";
    layer.style.display = layer.hidden ? "none" : "block";
    if (layer.hidden) return;
    const [left, top, w, h] = plot.rect, [x0, y0, x1, y1] = plot.viewport.bounds();
    layer.width = plot.canvas.width;
    layer.height = plot.canvas.height;
    layer.style.width = plot.canvas.style.width;
    layer.style.height = plot.canvas.style.height;
    const ctx = layer.getContext("2d");
    ctx.scale(layer.width / parseFloat(layer.style.width), layer.height / parseFloat(layer.style.height));
    ctx.translate(left, top);
    ctx.beginPath();
    ctx.rect(0, 0, w, h);
    ctx.clip();
    const marks = points.map((s) => {
      const [u, v] = hammer(s.lon, s.lat);
      return { ...s, x: (u - x0) * w / (x1 - x0), y: (y1 - v) * h / (y1 - y0) };
    }).filter((s) => s.x >= 0 && s.x <= w && s.y >= 0 && s.y <= h);
    ctx.font = "bold 11px system-ui";
    ctx.textBaseline = "middle";
    ctx.lineJoin = "round";
    const boxes = marks.map(({ x, y }) => [x - 5, y - 5, x + 5, y + 5]);
    for (const { code, x, y, working } of marks) {
      const color = working ? "#ffdb60" : "#62ffff";
      ctx.beginPath();
      if (working) ctx.rect(x - 3, y - 3, 6, 6);
      else ctx.arc(x, y, 4, 0, Math.PI * 2);
      ctx.strokeStyle = "#000";
      ctx.lineWidth = 3;
      ctx.stroke();
      ctx.strokeStyle = color;
      ctx.lineWidth = 1.5;
      ctx.stroke();
      const width = ctx.measureText(code).width + 4;
      for (const [l, t] of [[x + 5, y - 7], [x - width - 5, y - 7], [x - width / 2, y - 20], [x - width / 2, y + 6]]) {
        if (l < 0 || t < 0 || l + width > w || t + 14 > h || boxes.some(([a, b, c, d]) => l < c && l + width > a && t < d && t + 14 > b)) continue;
        boxes.push([l, t, l + width, t + 14]);
        ctx.lineWidth = 3;
        ctx.strokeStyle = "#000";
        ctx.strokeText(code, l + 2, t + 7);
        ctx.fillStyle = color;
        ctx.fillText(code, l + 2, t + 7);
        break;
      }
    }
  }
  function update(seconds) {
    time = seconds;
    info.hidden = mode.value === "off";
    if (info.hidden) {
      paint();
      return;
    }
    const sun = solarLongitude(time - 12 * 3600);
    const established = active(catalogue.established, sun);
    const working = mode.value === "both" ? active(catalogue.working, sun) : [];
    points = [...established, ...working.map((s) => ({ ...s, working: true }))];
    info.querySelector("summary").textContent = "\u25CB " + established.length + " established" + (mode.value === "both" ? " \xB7 \u25A1 " + working.length + " working" : "") + " \xB7 \u03BB\u2609 " + sun.toFixed(1) + "\xB0";
    info.querySelector("ul").replaceChildren(...points.map((s) => {
      const item = document.createElement("li");
      item.textContent = (s.working ? "\u25A1 " : "\u25CB ") + s.code + " \u2014 " + s.name + " (" + s.lon.toFixed(1) + "\xB0, " + s.lat.toFixed(1) + "\xB0)";
      return item;
    }));
    paint();
  }
  new MutationObserver(paint).observe(plot.root, { attributes: true, attributeFilter: ["data-view-bounds"] });
  try {
    const saved = localStorage.getItem("pansy-iau");
    if (["off", "established", "both"].includes(saved)) mode.value = saved;
  } catch {
  }
  mode.onchange = () => {
    try {
      localStorage.setItem("pansy-iau", mode.value);
    } catch {
    }
    update(time);
  };
  return update;
}

// web/transfer.mjs
function age(iso, now = Date.now()) {
  const seconds = (now - Date.parse(iso)) / 1e3;
  if (!Number.isFinite(seconds)) return "unknown";
  if (seconds < -120) return "clock ahead";
  const m = Math.max(0, Math.floor(seconds / 60));
  return m < 1 ? "<1 min" : m < 60 ? m + " min" : Math.floor(m / 60) + " h " + m % 60 + " min";
}
function transferState(c) {
  const code = c.last_rsync_exit_code ?? c.last_recorded_rsync_exit_code;
  const last = code == null ? "No result" : Number(code) === 0 ? "OK" : Number(code) === 30 ? "Timed out (30)" : "Failed (" + code + ")";
  return last + (c.rsync_active ? " \xB7 " + (Number(code) > 0 ? "retry active" : "running") : "");
}
function transferSummary(report, previous, now = Date.now()) {
  const channels = report.channels || [];
  const updated = Date.parse(report.generated_utc);
  const stale = !Number.isFinite(updated) || now - updated > 15 * 6e4 || updated > now + 12e4;
  const failures = channels.filter((c) => Number(c.last_rsync_exit_code ?? c.last_recorded_rsync_exit_code) > 0).length;
  const comparable = previous && Date.parse(previous.generated_utc) < updated;
  const moved = channels.filter((c) => Date.parse(c.newest_entry_utc) > Date.parse(previous?.channels?.find((p) => p.channel === c.channel)?.newest_entry_utc));
  const latest = channels.map((c) => Date.parse(c.newest_entry_utc)).filter(Number.isFinite);
  const lag = latest.length ? now - Math.max(...latest) : Infinity;
  const state = stale ? "Report delayed" : !latest.length ? "No records" : failures ? "Transfer errors" : lag > 36e5 ? "Data delayed" : comparable && moved.length ? "New data received" : "Last transfers checked";
  const detail = comparable ? moved.length ? moved.length + (moved.length === 1 ? " channel" : " channels") + " advanced since previous report" : "No newer records since previous report" : "";
  return { warning: stale || failures > 0 || lag > 36e5, text: [state, failures ? failures + " of " + channels.length + " last attempts failed" : "", detail, "report age " + age(report.generated_utc, now)].filter(Boolean).join(" \xB7 ") };
}
var newestFirst = (frames) => [...frames].sort((a, b) => b.epoch_unix_s - a.epoch_unix_s);

// web/meteor_beam_contours.mjs
var beamContours = { "-10": [[[-2.37, -3.25], [-2.25, -3.3], [-2, -3.39], [-1.75, -3.44], [-1.5, -3.44], [-1.25, -3.39], [-1, -3.26], [-0.98, -3.25], [-0.83, -3], [-0.81, -2.75], [-0.88, -2.5], [-1, -2.26], [-1.01, -2.25], [-1.19, -2], [-1.25, -1.92], [-1.39, -1.75], [-1.5, -1.62], [-1.61, -1.5], [-1.75, -1.35], [-1.85, -1.25], [-2, -1.1], [-2.1, -1], [-2.25, -0.86], [-2.39, -0.75], [-2.5, -0.65], [-2.71, -0.5], [-2.75, -0.47], [-3, -0.35], [-3.25, -0.32], [-3.5, -0.46], [-3.53, -0.5], [-3.67, -0.75], [-3.73, -1], [-3.75, -1.25], [-3.72, -1.5], [-3.65, -1.75], [-3.56, -2], [-3.5, -2.14], [-3.44, -2.25], [-3.28, -2.5], [-3.25, -2.54], [-3.06, -2.75], [-3, -2.81], [-2.78, -3], [-2.75, -3.02], [-2.5, -3.18], [-2.37, -3.25]], [[3.64, -3.25], [3.75, -3.31], [4, -3.33], [4.14, -3.25], [4.25, -3.14], [4.31, -3], [4.34, -2.75], [4.3, -2.5], [4.25, -2.37], [4.18, -2.25], [4, -2], [4, -2], [3.75, -1.87], [3.5, -1.97], [3.49, -2], [3.39, -2.25], [3.35, -2.5], [3.36, -2.75], [3.43, -3], [3.5, -3.12], [3.64, -3.25]], [[0.58, -2.25], [0.75, -2.35], [1, -2.39], [1.25, -2.28], [1.28, -2.25], [1.49, -2], [1.5, -1.99], [1.63, -1.75], [1.75, -1.51], [1.75, -1.5], [1.82, -1.25], [1.86, -1], [1.86, -0.75], [1.83, -0.5], [1.76, -0.25], [1.75, -0.22], [1.64, 0], [1.51, 0.25], [1.5, 0.27], [1.33, 0.5], [1.25, 0.6], [1.13, 0.75], [1, 0.9], [0.9, 1], [0.75, 1.16], [0.66, 1.25], [0.5, 1.4], [0.39, 1.5], [0.25, 1.63], [0.11, 1.75], [0, 1.85], [-0.2, 2], [-0.25, 2.05], [-0.5, 2.22], [-0.58, 2.25], [-0.75, 2.35], [-1, 2.39], [-1.25, 2.29], [-1.28, 2.25], [-1.49, 2], [-1.5, 1.99], [-1.63, 1.75], [-1.75, 1.51], [-1.75, 1.5], [-1.82, 1.25], [-1.86, 1], [-1.86, 0.75], [-1.83, 0.5], [-1.76, 0.25], [-1.75, 0.22], [-1.64, 0], [-1.51, -0.25], [-1.5, -0.27], [-1.33, -0.5], [-1.25, -0.6], [-1.13, -0.75], [-1, -0.9], [-0.9, -1], [-0.75, -1.16], [-0.66, -1.25], [-0.5, -1.4], [-0.39, -1.5], [-0.25, -1.63], [-0.1, -1.75], [0, -1.85], [0.2, -2], [0.25, -2.05], [0.5, -2.22], [0.58, -2.25]], [[2.71, 0.5], [2.75, 0.47], [3, 0.35], [3.25, 0.32], [3.5, 0.46], [3.53, 0.5], [3.67, 0.75], [3.74, 1], [3.75, 1.25], [3.72, 1.5], [3.65, 1.75], [3.56, 2], [3.5, 2.14], [3.44, 2.25], [3.28, 2.5], [3.25, 2.54], [3.06, 2.75], [3, 2.81], [2.78, 3], [2.75, 3.02], [2.5, 3.18], [2.38, 3.25], [2.25, 3.31], [2, 3.39], [1.75, 3.44], [1.5, 3.45], [1.25, 3.39], [1, 3.26], [0.99, 3.25], [0.83, 3], [0.81, 2.75], [0.88, 2.5], [1, 2.27], [1.01, 2.25], [1.19, 2], [1.25, 1.92], [1.39, 1.75], [1.5, 1.63], [1.62, 1.5], [1.75, 1.35], [1.85, 1.25], [2, 1.1], [2.11, 1], [2.25, 0.86], [2.39, 0.75], [2.5, 0.65], [2.71, 0.5]], [[-3.99, 2], [-3.75, 1.87], [-3.5, 1.97], [-3.48, 2], [-3.39, 2.25], [-3.35, 2.5], [-3.35, 2.75], [-3.42, 3], [-3.5, 3.14], [-3.63, 3.25], [-3.75, 3.32], [-4, 3.34], [-4.15, 3.25], [-4.25, 3.14], [-4.31, 3], [-4.33, 2.75], [-4.29, 2.5], [-4.25, 2.38], [-4.18, 2.25], [-4, 2], [-3.99, 2]], [[-2.39, 14.25], [-2.25, 14.19], [-2, 14.1], [-1.75, 14.05], [-1.5, 14.05], [-1.25, 14.12], [-1, 14.25], [-1, 14.25], [-0.85, 14.5], [-0.82, 14.75], [-0.89, 15], [-1, 15.25], [-1, 15.25], [-1.17, 15.5], [-1.25, 15.6], [-1.37, 15.75], [-1.5, 15.92], [-1.57, 16], [-1.75, 16.2], [-1.79, 16.25], [-2, 16.47], [-2.03, 16.5], [-2.25, 16.71], [-2.29, 16.75], [-2.5, 16.94], [-2.59, 17], [-2.75, 17.13], [-2.97, 17.25], [-3, 17.27], [-3.25, 17.32], [-3.44, 17.25], [-3.5, 17.22], [-3.66, 17], [-3.75, 16.81], [-3.77, 16.75], [-3.8, 16.5], [-3.79, 16.25], [-3.76, 16], [-3.75, 15.97], [-3.68, 15.75], [-3.58, 15.5], [-3.5, 15.32], [-3.46, 15.25], [-3.29, 15], [-3.25, 14.95], [-3.07, 14.75], [-3, 14.68], [-2.79, 14.5], [-2.75, 14.47], [-2.5, 14.31], [-2.39, 14.25]], [[3.64, 14.25], [3.75, 14.18], [4, 14.15], [4.19, 14.25], [4.25, 14.3], [4.35, 14.5], [4.39, 14.75], [4.36, 15], [4.27, 15.25], [4.25, 15.29], [4.09, 15.5], [4, 15.6], [3.75, 15.72], [3.5, 15.55], [3.48, 15.5], [3.4, 15.25], [3.36, 15], [3.37, 14.75], [3.44, 14.5], [3.5, 14.39], [3.64, 14.25]], [[0.63, 15.25], [0.75, 15.17], [1, 15.12], [1.25, 15.23], [1.26, 15.25], [1.48, 15.5], [1.5, 15.53], [1.62, 15.75], [1.75, 16], [1.75, 16], [1.82, 16.25], [1.88, 16.5], [1.9, 16.75], [1.88, 17], [1.82, 17.25], [1.75, 17.49], [1.74, 17.5], [1.61, 17.75], [1.5, 17.96], [1.47, 18], [1.29, 18.25], [1.25, 18.3], [1.08, 18.5], [1, 18.6], [0.86, 18.75], [0.75, 18.87], [0.62, 19], [0.5, 19.13], [0.37, 19.25], [0.25, 19.36], [0.09, 19.5], [0, 19.59], [-0.2, 19.75], [-0.25, 19.8], [-0.5, 19.98], [-0.54, 20], [-0.75, 20.12], [-1, 20.18], [-1.25, 20.08], [-1.31, 20], [-1.5, 19.78], [-1.52, 19.75], [-1.65, 19.5], [-1.75, 19.3], [-1.77, 19.25], [-1.84, 19], [-1.89, 18.75], [-1.9, 18.5], [-1.88, 18.25], [-1.82, 18], [-1.75, 17.79], [-1.73, 17.75], [-1.6, 17.5], [-1.5, 17.32], [-1.45, 17.25], [-1.27, 17], [-1.25, 16.97], [-1.06, 16.75], [-1, 16.67], [-0.84, 16.5], [-0.75, 16.41], [-0.59, 16.25], [-0.5, 16.15], [-0.33, 16], [-0.25, 15.92], [-0.06, 15.75], [0, 15.69], [0.24, 15.5], [0.25, 15.49], [0.5, 15.31], [0.63, 15.25]], [[3.07, 18], [3.25, 17.96], [3.36, 18], [3.5, 18.06], [3.65, 18.25], [3.75, 18.45], [3.77, 18.5], [3.81, 18.75], [3.81, 19], [3.79, 19.25], [3.75, 19.43], [3.73, 19.5], [3.64, 19.75], [3.53, 20], [3.5, 20.05], [3.37, 20.25], [3.25, 20.42], [3.18, 20.5], [3, 20.68], [2.92, 20.75], [2.75, 20.88], [2.58, 21], [2.5, 21.05], [2.25, 21.16], [2.01, 21.25], [2, 21.25], [1.75, 21.29], [1.5, 21.28], [1.35, 21.25], [1.25, 21.22], [1, 21.05], [0.95, 21], [0.84, 20.75], [0.84, 20.5], [0.92, 20.25], [1, 20.08], [1.04, 20], [1.21, 19.75], [1.25, 19.7], [1.41, 19.5], [1.5, 19.38], [1.62, 19.25], [1.75, 19.09], [1.84, 19], [2, 18.82], [2.08, 18.75], [2.25, 18.58], [2.34, 18.5], [2.5, 18.35], [2.64, 18.25], [2.75, 18.16], [3, 18.01], [3.07, 18]], [[-4.06, 19.75], [-4, 19.69], [-3.75, 19.59], [-3.53, 19.75], [-3.5, 19.79], [-3.44, 20], [-3.4, 20.25], [-3.39, 20.5], [-3.43, 20.75], [-3.5, 20.92], [-3.56, 21], [-3.75, 21.16], [-4, 21.23], [-4.25, 21.11], [-4.33, 21], [-4.42, 20.75], [-4.43, 20.5], [-4.37, 20.25], [-4.26, 20], [-4.25, 19.98], [-4.06, 19.75]], [[15.93, -3.5], [16, -3.5], [16.05, -3.5], [16.25, -3.47], [16.5, -3.37], [16.66, -3.25], [16.75, -3.11], [16.79, -3], [16.79, -2.75], [16.75, -2.63], [16.7, -2.5], [16.56, -2.25], [16.5, -2.17], [16.37, -2], [16.25, -1.85], [16.16, -1.75], [16, -1.57], [15.93, -1.5], [15.75, -1.31], [15.69, -1.25], [15.5, -1.06], [15.43, -1], [15.25, -0.84], [15.14, -0.75], [15, -0.63], [14.8, -0.5], [14.75, -0.46], [14.5, -0.34], [14.25, -0.32], [14, -0.45], [13.96, -0.5], [13.82, -0.75], [13.75, -0.99], [13.75, -1], [13.74, -1.25], [13.75, -1.36], [13.77, -1.5], [13.83, -1.75], [13.92, -2], [14, -2.17], [14.04, -2.25], [14.21, -2.5], [14.25, -2.56], [14.42, -2.75], [14.5, -2.83], [14.7, -3], [14.75, -3.04], [15, -3.2], [15.08, -3.25], [15.25, -3.33], [15.5, -3.42], [15.75, -3.49], [15.93, -3.5]], [[21.43, -3.25], [21.5, -3.31], [21.75, -3.4], [22, -3.35], [22.11, -3.25], [22.25, -3], [22.25, -2.98], [22.26, -2.75], [22.25, -2.72], [22.18, -2.5], [22.05, -2.25], [22, -2.17], [21.82, -2], [21.75, -1.95], [21.5, -1.9], [21.38, -2], [21.25, -2.18], [21.23, -2.25], [21.19, -2.5], [21.19, -2.75], [21.24, -3], [21.25, -3.02], [21.43, -3.25]], [[18.17, -2.25], [18.25, -2.31], [18.5, -2.41], [18.75, -2.42], [19, -2.29], [19.03, -2.25], [19.24, -2], [19.25, -1.98], [19.37, -1.75], [19.5, -1.5], [19.5, -1.5], [19.57, -1.25], [19.6, -1], [19.6, -0.75], [19.57, -0.5], [19.5, -0.26], [19.5, -0.25], [19.37, 0], [19.25, 0.22], [19.23, 0.25], [19.05, 0.5], [19, 0.56], [18.84, 0.75], [18.75, 0.85], [18.6, 1], [18.5, 1.11], [18.35, 1.25], [18.25, 1.35], [18.08, 1.5], [18, 1.57], [17.79, 1.75], [17.75, 1.79], [17.5, 1.99], [17.48, 2], [17.25, 2.17], [17.1, 2.25], [17, 2.32], [16.75, 2.41], [16.5, 2.41], [16.26, 2.25], [16.25, 2.24], [16.07, 2], [16, 1.92], [15.92, 1.75], [15.8, 1.5], [15.75, 1.37], [15.72, 1.25], [15.68, 1], [15.68, 0.75], [15.72, 0.5], [15.75, 0.37], [15.79, 0.25], [15.91, 0], [16, -0.17], [16.05, -0.25], [16.23, -0.5], [16.25, -0.53], [16.44, -0.75], [16.5, -0.82], [16.67, -1], [16.75, -1.08], [16.92, -1.25], [17, -1.32], [17.19, -1.5], [17.25, -1.55], [17.48, -1.75], [17.5, -1.77], [17.75, -1.97], [17.8, -2], [18, -2.15], [18.17, -2.25]], [[20.5, 0.5], [20.5, 0.5], [20.75, 0.37], [21, 0.31], [21.25, 0.39], [21.37, 0.5], [21.5, 0.68], [21.53, 0.75], [21.59, 1], [21.6, 1.25], [21.58, 1.5], [21.53, 1.75], [21.5, 1.84], [21.44, 2], [21.32, 2.25], [21.25, 2.36], [21.16, 2.5], [21, 2.69], [20.95, 2.75], [20.75, 2.94], [20.67, 3], [20.5, 3.12], [20.3, 3.25], [20.25, 3.28], [20, 3.39], [19.75, 3.47], [19.6, 3.5], [19.5, 3.52], [19.25, 3.52], [19.11, 3.5], [19, 3.48], [18.75, 3.35], [18.62, 3.25], [18.5, 3.03], [18.49, 3], [18.49, 2.75], [18.5, 2.72], [18.59, 2.5], [18.73, 2.25], [18.75, 2.22], [18.92, 2], [19, 1.9], [19.13, 1.75], [19.25, 1.62], [19.36, 1.5], [19.5, 1.36], [19.61, 1.25], [19.75, 1.11], [19.88, 1], [20, 0.89], [20.17, 0.75], [20.25, 0.68], [20.5, 0.5]], [[13.49, 2], [13.5, 1.99], [13.75, 1.87], [14, 1.98], [14.01, 2], [14.11, 2.25], [14.16, 2.5], [14.15, 2.75], [14.09, 3], [14, 3.16], [13.89, 3.25], [13.75, 3.34], [13.5, 3.35], [13.31, 3.25], [13.25, 3.19], [13.17, 3], [13.14, 2.75], [13.19, 2.5], [13.25, 2.33], [13.3, 2.25], [13.49, 2]], [[-1.91, -21.25], [-1.75, -21.27], [-1.5, -21.27], [-1.37, -21.25], [-1.25, -21.22], [-1, -21.07], [-0.93, -21], [-0.81, -20.75], [-0.81, -20.5], [-0.89, -20.25], [-1, -20.03], [-1.02, -20], [-1.19, -19.75], [-1.25, -19.67], [-1.39, -19.5], [-1.5, -19.36], [-1.6, -19.25], [-1.75, -19.07], [-1.82, -19], [-2, -18.81], [-2.06, -18.75], [-2.25, -18.57], [-2.33, -18.5], [-2.5, -18.35], [-2.63, -18.25], [-2.75, -18.15], [-3, -18.01], [-3.06, -18], [-3.25, -17.96], [-3.36, -18], [-3.5, -18.07], [-3.64, -18.25], [-3.75, -18.46], [-3.76, -18.5], [-3.8, -18.75], [-3.81, -19], [-3.78, -19.25], [-3.75, -19.39], [-3.72, -19.5], [-3.63, -19.75], [-3.52, -20], [-3.5, -20.03], [-3.35, -20.25], [-3.25, -20.39], [-3.15, -20.5], [-3, -20.65], [-2.89, -20.75], [-2.75, -20.86], [-2.54, -21], [-2.5, -21.02], [-2.25, -21.14], [-2, -21.23], [-1.91, -21.25]], [[3.65, -21], [3.75, -21.09], [4, -21.16], [4.25, -21.08], [4.32, -21], [4.42, -20.75], [4.44, -20.5], [4.38, -20.25], [4.27, -20], [4.25, -19.96], [4.07, -19.75], [4, -19.68], [3.75, -19.6], [3.56, -19.75], [3.5, -19.84], [3.46, -20], [3.42, -20.25], [3.43, -20.5], [3.48, -20.75], [3.5, -20.8], [3.65, -21]], [[0.61, -20], [0.75, -20.09], [1, -20.15], [1.25, -20.06], [1.3, -20], [1.5, -19.79], [1.52, -19.75], [1.66, -19.5], [1.75, -19.32], [1.77, -19.25], [1.85, -19], [1.89, -18.75], [1.91, -18.5], [1.88, -18.25], [1.82, -18], [1.75, -17.78], [1.74, -17.75], [1.6, -17.5], [1.5, -17.33], [1.45, -17.25], [1.27, -17], [1.25, -16.97], [1.06, -16.75], [1, -16.68], [0.83, -16.5], [0.75, -16.42], [0.58, -16.25], [0.5, -16.17], [0.32, -16], [0.25, -15.93], [0.04, -15.75], [0, -15.71], [-0.25, -15.51], [-0.27, -15.5], [-0.5, -15.34], [-0.68, -15.25], [-0.75, -15.2], [-1, -15.15], [-1.25, -15.25], [-1.25, -15.25], [-1.48, -15.5], [-1.5, -15.52], [-1.62, -15.75], [-1.75, -15.99], [-1.75, -16], [-1.83, -16.25], [-1.88, -16.5], [-1.9, -16.75], [-1.88, -17], [-1.82, -17.25], [-1.75, -17.49], [-1.74, -17.5], [-1.61, -17.75], [-1.5, -17.95], [-1.47, -18], [-1.29, -18.25], [-1.25, -18.3], [-1.08, -18.5], [-1, -18.59], [-0.85, -18.75], [-0.75, -18.86], [-0.61, -19], [-0.5, -19.11], [-0.35, -19.25], [-0.25, -19.35], [-0.07, -19.5], [0, -19.57], [0.23, -19.75], [0.25, -19.77], [0.5, -19.95], [0.61, -20]], [[2.97, -17.25], [3, -17.27], [3.25, -17.32], [3.44, -17.25], [3.5, -17.22], [3.66, -17], [3.75, -16.8], [3.76, -16.75], [3.79, -16.5], [3.79, -16.25], [3.75, -16], [3.75, -15.99], [3.68, -15.75], [3.58, -15.5], [3.5, -15.34], [3.45, -15.25], [3.28, -15], [3.25, -14.96], [3.06, -14.75], [3, -14.7], [2.77, -14.5], [2.75, -14.48], [2.5, -14.33], [2.36, -14.25], [2.25, -14.2], [2, -14.12], [1.75, -14.07], [1.5, -14.06], [1.25, -14.12], [1, -14.24], [0.99, -14.25], [0.83, -14.5], [0.8, -14.75], [0.87, -15], [0.98, -15.25], [1, -15.28], [1.16, -15.5], [1.25, -15.63], [1.35, -15.75], [1.5, -15.94], [1.56, -16], [1.75, -16.22], [1.78, -16.25], [2, -16.48], [2.02, -16.5], [2.25, -16.72], [2.28, -16.75], [2.5, -16.94], [2.59, -17], [2.75, -17.13], [2.97, -17.25]], [[-4.1, -15.5], [-4, -15.61], [-3.75, -15.72], [-3.5, -15.54], [-3.48, -15.5], [-3.42, -15.25], [-3.39, -15], [-3.4, -14.75], [-3.47, -14.5], [-3.5, -14.45], [-3.71, -14.25], [-3.75, -14.22], [-4, -14.18], [-4.16, -14.25], [-4.25, -14.32], [-4.35, -14.5], [-4.39, -14.75], [-4.36, -15], [-4.28, -15.25], [-4.25, -15.3], [-4.1, -15.5]], [[-19.55, -3.5], [-19.5, -3.51], [-19.25, -3.52], [-19.13, -3.5], [-19, -3.48], [-18.75, -3.36], [-18.62, -3.25], [-18.5, -3.05], [-18.48, -3], [-18.48, -2.75], [-18.5, -2.7], [-18.57, -2.5], [-18.72, -2.25], [-18.75, -2.2], [-18.9, -2], [-19, -1.88], [-19.12, -1.75], [-19.25, -1.6], [-19.34, -1.5], [-19.5, -1.34], [-19.59, -1.25], [-19.75, -1.09], [-19.86, -1], [-20, -0.87], [-20.15, -0.75], [-20.25, -0.66], [-20.48, -0.5], [-20.5, -0.48], [-20.75, -0.36], [-21, -0.31], [-21.25, -0.4], [-21.35, -0.5], [-21.5, -0.73], [-21.51, -0.75], [-21.57, -1], [-21.59, -1.25], [-21.56, -1.5], [-21.51, -1.75], [-21.5, -1.79], [-21.42, -2], [-21.3, -2.25], [-21.25, -2.33], [-21.13, -2.5], [-21, -2.66], [-20.92, -2.75], [-20.75, -2.91], [-20.64, -3], [-20.5, -3.1], [-20.27, -3.25], [-20.25, -3.26], [-20, -3.37], [-19.75, -3.46], [-19.55, -3.5]], [[-13.99, -3.25], [-13.75, -3.39], [-13.5, -3.39], [-13.28, -3.25], [-13.25, -3.22], [-13.16, -3], [-13.15, -2.75], [-13.2, -2.5], [-13.25, -2.37], [-13.32, -2.25], [-13.5, -2.01], [-13.51, -2], [-13.75, -1.87], [-14, -1.95], [-14.03, -2], [-14.13, -2.25], [-14.19, -2.5], [-14.19, -2.75], [-14.13, -3], [-14, -3.24], [-13.99, -3.25]], [[-17.1, -2.25], [-17, -2.32], [-16.75, -2.42], [-16.5, -2.42], [-16.26, -2.25], [-16.25, -2.25], [-16.07, -2], [-16, -1.91], [-15.92, -1.75], [-15.81, -1.5], [-15.75, -1.34], [-15.73, -1.25], [-15.69, -1], [-15.69, -0.75], [-15.73, -0.5], [-15.75, -0.41], [-15.81, -0.25], [-15.92, 0], [-16, 0.15], [-16.07, 0.25], [-16.24, 0.5], [-16.25, 0.52], [-16.45, 0.75], [-16.5, 0.81], [-16.68, 1], [-16.75, 1.07], [-16.93, 1.25], [-17, 1.32], [-17.2, 1.5], [-17.25, 1.55], [-17.48, 1.75], [-17.5, 1.77], [-17.75, 1.97], [-17.79, 2], [-18, 2.16], [-18.16, 2.25], [-18.25, 2.32], [-18.5, 2.42], [-18.75, 2.44], [-19, 2.3], [-19.03, 2.25], [-19.23, 2], [-19.25, 1.98], [-19.37, 1.75], [-19.49, 1.5], [-19.5, 1.47], [-19.56, 1.25], [-19.59, 1], [-19.59, 0.75], [-19.55, 0.5], [-19.5, 0.3], [-19.48, 0.25], [-19.36, 0], [-19.25, -0.2], [-19.22, -0.25], [-19.04, -0.5], [-19, -0.55], [-18.83, -0.75], [-18.75, -0.84], [-18.59, -1], [-18.5, -1.1], [-18.34, -1.25], [-18.25, -1.34], [-18.07, -1.5], [-18, -1.57], [-17.79, -1.75], [-17.75, -1.79], [-17.5, -1.99], [-17.48, -2], [-17.25, -2.17], [-17.1, -2.25]], [[-14.82, 0.5], [-14.75, 0.45], [-14.5, 0.33], [-14.25, 0.32], [-14, 0.46], [-13.97, 0.5], [-13.83, 0.75], [-13.77, 1], [-13.75, 1.25], [-13.78, 1.5], [-13.85, 1.75], [-13.94, 2], [-14, 2.14], [-14.06, 2.25], [-14.22, 2.5], [-14.25, 2.54], [-14.44, 2.75], [-14.5, 2.81], [-14.72, 3], [-14.75, 3.03], [-15, 3.19], [-15.1, 3.25], [-15.25, 3.32], [-15.5, 3.41], [-15.75, 3.48], [-15.98, 3.5], [-16, 3.5], [-16.02, 3.5], [-16.25, 3.47], [-16.5, 3.37], [-16.66, 3.25], [-16.75, 3.11], [-16.8, 3], [-16.8, 2.75], [-16.75, 2.61], [-16.71, 2.5], [-16.56, 2.25], [-16.5, 2.16], [-16.38, 2], [-16.25, 1.84], [-16.18, 1.75], [-16, 1.55], [-15.95, 1.5], [-15.75, 1.29], [-15.71, 1.25], [-15.5, 1.04], [-15.45, 1], [-15.25, 0.82], [-15.16, 0.75], [-15, 0.62], [-14.82, 0.5]], [[-21.8, 2], [-21.75, 1.96], [-21.5, 1.89], [-21.35, 2], [-21.25, 2.11], [-21.2, 2.25], [-21.15, 2.5], [-21.14, 2.75], [-21.19, 3], [-21.25, 3.15], [-21.33, 3.25], [-21.5, 3.4], [-21.75, 3.47], [-22, 3.4], [-22.14, 3.25], [-22.25, 3], [-22.24, 2.75], [-22.16, 2.5], [-22.04, 2.25], [-22, 2.2], [-21.8, 2]]], "-3": [[[-0.09, -1], [0, -1.06], [0.25, -1.18], [0.5, -1.23], [0.75, -1.2], [1, -1.01], [1.01, -1], [1.1, -0.75], [1.12, -0.5], [1.08, -0.25], [1, -0.01], [1, 0], [0.85, 0.25], [0.75, 0.39], [0.66, 0.5], [0.5, 0.67], [0.42, 0.75], [0.25, 0.89], [0.09, 1], [0, 1.06], [-0.25, 1.18], [-0.5, 1.23], [-0.75, 1.2], [-1, 1.01], [-1.01, 1], [-1.1, 0.75], [-1.12, 0.5], [-1.08, 0.25], [-1, 0.01], [-1, 0], [-0.85, -0.25], [-0.75, -0.39], [-0.66, -0.5], [-0.5, -0.67], [-0.42, -0.75], [-0.25, -0.89], [-0.09, -1]], [[0.02, 16.5], [0.25, 16.4], [0.5, 16.34], [0.75, 16.37], [0.94, 16.5], [1, 16.56], [1.09, 16.75], [1.14, 17], [1.13, 17.25], [1.06, 17.5], [1, 17.66], [0.95, 17.75], [0.8, 18], [0.75, 18.07], [0.6, 18.25], [0.5, 18.36], [0.35, 18.5], [0.25, 18.58], [0.02, 18.75], [0, 18.76], [-0.25, 18.88], [-0.5, 18.93], [-0.75, 18.9], [-0.98, 18.75], [-1, 18.72], [-1.1, 18.5], [-1.15, 18.25], [-1.12, 18], [-1.06, 17.75], [-1, 17.61], [-0.94, 17.5], [-0.79, 17.25], [-0.75, 17.2], [-0.58, 17], [-0.5, 16.91], [-0.32, 16.75], [-0.25, 16.69], [0, 16.51], [0.02, 16.5]], [[18.14, -1.25], [18.25, -1.26], [18.3, -1.25], [18.5, -1.19], [18.71, -1], [18.75, -0.92], [18.81, -0.75], [18.82, -0.5], [18.78, -0.25], [18.75, -0.16], [18.68, 0], [18.54, 0.25], [18.5, 0.3], [18.34, 0.5], [18.25, 0.6], [18.09, 0.75], [18, 0.83], [17.78, 1], [17.75, 1.02], [17.5, 1.15], [17.25, 1.24], [17.1, 1.25], [17, 1.26], [16.97, 1.25], [16.75, 1.17], [16.57, 1], [16.5, 0.86], [16.46, 0.75], [16.45, 0.5], [16.49, 0.25], [16.5, 0.22], [16.59, 0], [16.73, -0.25], [16.75, -0.28], [16.93, -0.5], [17, -0.58], [17.17, -0.75], [17.25, -0.82], [17.49, -1], [17.5, -1.01], [17.75, -1.14], [18, -1.23], [18.14, -1.25]], [[-0.01, -18.75], [0, -18.75], [0.25, -18.87], [0.5, -18.93], [0.75, -18.9], [0.98, -18.75], [1, -18.73], [1.11, -18.5], [1.15, -18.25], [1.13, -18], [1.06, -17.75], [1, -17.61], [0.94, -17.5], [0.78, -17.25], [0.75, -17.2], [0.58, -17], [0.5, -16.92], [0.31, -16.75], [0.25, -16.7], [0, -16.52], [-0.04, -16.5], [-0.25, -16.41], [-0.5, -16.35], [-0.75, -16.38], [-0.95, -16.5], [-1, -16.56], [-1.1, -16.75], [-1.15, -17], [-1.13, -17.25], [-1.06, -17.5], [-1, -17.66], [-0.95, -17.75], [-0.8, -18], [-0.75, -18.06], [-0.59, -18.25], [-0.5, -18.35], [-0.34, -18.5], [-0.25, -18.57], [-0.01, -18.75]], [[-17.13, -1.25], [-17, -1.26], [-16.96, -1.25], [-16.75, -1.17], [-16.58, -1], [-16.5, -0.85], [-16.47, -0.75], [-16.46, -0.5], [-16.49, -0.25], [-16.5, -0.23], [-16.6, 0], [-16.74, 0.25], [-16.75, 0.27], [-16.93, 0.5], [-17, 0.57], [-17.18, 0.75], [-17.25, 0.81], [-17.49, 1], [-17.5, 1.01], [-17.75, 1.14], [-18, 1.24], [-18.11, 1.25], [-18.25, 1.26], [-18.31, 1.25], [-18.5, 1.19], [-18.7, 1], [-18.75, 0.91], [-18.8, 0.75], [-18.82, 0.5], [-18.77, 0.25], [-18.75, 0.18], [-18.67, 0], [-18.53, -0.25], [-18.5, -0.29], [-18.33, -0.5], [-18.25, -0.59], [-18.09, -0.75], [-18, -0.83], [-17.77, -1], [-17.75, -1.02], [-17.5, -1.15], [-17.25, -1.24], [-17.13, -1.25]]] };

// web/lib/interactive_series.js?v=mobile-1
import init, { SeriesView, PlotViewport } from "../pkg/releases/b176bfd865b75a9a/rustplotlib_web.js";
var PlotControlGroup = class {
  element = document.createElement("div");
  members = /* @__PURE__ */ new Set();
  buttons = /* @__PURE__ */ new Map();
  mode = "scroll";
  constructor() {
    this.element.className = "rustplotlib-controls";
    this.element.setAttribute("role", "toolbar");
    this.element.setAttribute("aria-label", "Plot navigation");
    this.element.style.cssText = "display:flex;gap:5px;align-items:center;flex-wrap:wrap;margin:5px 0;font:12px system-ui";
    const button = (text, action) => {
      const b = document.createElement("button");
      b.type = "button";
      b.textContent = text;
      b.onclick = action;
      this.element.append(b);
      return b;
    };
    for (const [mode, label] of [["scroll", "Scroll"], ["zoom", "Zoom"], ["pan", "Pan"]]) this.buttons.set(mode, button(label, () => this.setMode(mode)));
    button("+", () => this.zoom(0.7)).setAttribute("aria-label", "Zoom in");
    button("\u2212", () => this.zoom(1 / 0.7)).setAttribute("aria-label", "Zoom out");
    button("Reset view", () => this.reset());
    const help = document.createElement("span");
    help.textContent = "Scroll page normally \xB7 select Zoom/Pan to drag";
    help.style.cssText = "color:var(--muted,#526b7d);font-size:11px";
    this.element.append(help);
    this.setMode("scroll");
  }
  add(member) {
    this.members.add(member);
    member.modeChanged(this.mode);
    return () => this.members.delete(member);
  }
  setMode(mode) {
    this.mode = mode;
    for (const [key2, b] of this.buttons) b.setAttribute("aria-pressed", String(key2 === mode));
    this.members.forEach((m) => m.modeChanged(mode));
  }
  reset() {
    this.setMode("scroll");
    this.members.forEach((m) => {
      m.viewport.reset();
      m.changed();
    });
  }
  zoom(factor) {
    this.members.forEach((m) => {
      m.viewport.zoom(0.5, 0.5, factor);
      m.changed();
    });
  }
};
function bindPlotNavigation(options) {
  const { canvas, viewport, controls, point, changed, box } = options, abort = new AbortController(), signal = abort.signal;
  let drag;
  const cancel = () => {
    if (drag && canvas.hasPointerCapture(drag.id)) canvas.releasePointerCapture(drag.id);
    drag = void 0;
    box?.();
  };
  const remove = controls.add({ viewport, changed, modeChanged(mode) {
    cancel();
    canvas.style.touchAction = mode === "scroll" ? "pan-y pinch-zoom" : "none";
    canvas.style.cursor = mode === "pan" ? "grab" : mode === "zoom" ? "crosshair" : "auto";
  } });
  canvas.addEventListener("wheel", (e) => {
    if (controls.mode === "scroll") return;
    e.preventDefault();
    const [x, y] = point(e);
    viewport.zoom(x, y, Math.exp(Math.max(-1, Math.min(1, e.deltaY * 2e-3))));
    changed();
  }, { passive: false, signal });
  canvas.addEventListener("dblclick", (e) => {
    e.preventDefault();
    controls.reset();
  }, { signal });
  canvas.addEventListener("keydown", (e) => {
    if (e.key === "Escape" || e.key === "Home") {
      e.preventDefault();
      controls.reset();
    }
  }, { signal });
  canvas.addEventListener("pointerdown", (e) => {
    if (e.button !== 0 || controls.mode === "scroll") return;
    e.preventDefault();
    const [x, y] = point(e);
    drag = { id: e.pointerId, x, y, lastX: x, lastY: y, pan: controls.mode === "pan" || e.shiftKey };
    canvas.setPointerCapture(e.pointerId);
  }, { signal });
  canvas.addEventListener("pointermove", (e) => {
    const d = drag;
    if (!d || d.id !== e.pointerId) return;
    const [x, y] = point(e);
    if (d.pan) {
      viewport.pan(d.lastX - x, d.lastY - y);
      d.lastX = x;
      d.lastY = y;
      changed();
    } else box?.([d.x, d.y, x, y]);
  }, { signal });
  canvas.addEventListener("pointerup", (e) => {
    const d = drag;
    if (!d || d.id !== e.pointerId) return;
    const [x, y] = point(e);
    cancel();
    if (!d.pan) {
      if (Math.abs(x - d.x) + Math.abs(y - d.y) > 0.015) {
        viewport.zoom_box(d.x, d.y, x, y);
        changed();
      } else options.select?.(x, y);
    }
  }, { signal });
  canvas.addEventListener("pointercancel", cancel, { signal });
  canvas.addEventListener("lostpointercapture", cancel, { signal });
  return () => {
    cancel();
    remove();
    abort.abort();
  };
}
var ready;
var fontReady;
function loadPlotFont() {
  return fontReady ??= new FontFace("RustplotlibPagella", `url("${new URL("../fonts/texgyrepagella-regular.otf", import.meta.url)}")`).load().then((font) => {
    document.fonts.add(font);
  }).catch((error) => {
    fontReady = void 0;
    throw error;
  });
}
var InteractiveSeriesPlot = class _InteractiveSeriesPlot {
  constructor(root, spec, height, controls) {
    this.root = root;
    this.spec = spec;
    this.height = height;
    this.specJSON = JSON.stringify(spec);
    const group = controls || new PlotControlGroup();
    const stage = document.createElement("div");
    stage.style.cssText = "position:relative;background:white;";
    this.canvas.style.cssText = "display:block;width:100%";
    this.canvas.tabIndex = 0;
    this.box.style.cssText = "position:absolute;display:none;pointer-events:none;border:1px dashed #12669a;background:#12669a22";
    this.colorButton.type = "button";
    this.colorButton.setAttribute("aria-label", "Adjust color limits");
    this.colorButton.title = "Adjust color limits";
    this.colorButton.style.cssText = "position:absolute;z-index:2;border:0;background:transparent;padding:0;cursor:pointer";
    this.colorButton.onclick = () => this.editColors(stage);
    stage.append(this.canvas, this.box, this.colorButton);
    root.replaceChildren(...controls ? [stage] : [group.element, stage]);
    this.view = new SeriesView(this.canvas);
    this.observer = new ResizeObserver(() => this.schedule());
    this.observer.observe(root);
    const point = (e) => {
      const r = this.canvas.getBoundingClientRect();
      return [Math.max(0, Math.min(1, (e.clientX - r.left - this.rect[0]) / this.rect[2])), Math.max(0, Math.min(1, 1 - (e.clientY - r.top - this.rect[1]) / this.rect[3]))];
    };
    this.unbind = bindPlotNavigation({ canvas: this.canvas, viewport: this.viewport, controls: group, point, changed: () => this.draw(), box: (b) => {
      if (!b) {
        this.box.style.display = "none";
        return;
      }
      const [x0, y0, x, y] = b;
      Object.assign(this.box.style, { display: "block", left: this.rect[0] + Math.min(x, x0) * this.rect[2] + "px", top: this.rect[1] + (1 - Math.max(y, y0)) * this.rect[3] + "px", width: Math.abs(x - x0) * this.rect[2] + "px", height: Math.abs(y - y0) * this.rect[3] + "px" });
    } });
    this.draw();
  }
  viewport = new PlotViewport();
  canvas = document.createElement("canvas");
  view;
  observer;
  rect = [0, 0, 1, 1];
  box = document.createElement("div");
  unbind;
  pending = 0;
  specJSON;
  colorButton = document.createElement("button");
  editor;
  colorOverride;
  static async mount(root, spec, options = {}) {
    ready ??= init().catch((error) => {
      ready = void 0;
      throw error;
    });
    await Promise.all([ready, loadPlotFont()]);
    return new _InteractiveSeriesPlot(root, spec, options.height || 300, options.controls);
  }
  setHeight(height) {
    this.height = height;
    this.schedule();
  }
  setSpec(spec) {
    if (this.colorOverride) {
      spec = { ...spec, ...spec.field ? { field: { ...spec.field, limits: this.colorOverride } } : {}, ...spec.sky ? { sky: { ...spec.sky, limits: this.colorOverride } } : {} };
    }
    const next = JSON.stringify(spec);
    if (next === this.specJSON) return;
    this.spec = spec;
    this.specJSON = next;
    this.draw();
  }
  editColors(stage) {
    this.editor?.remove();
    const editor = document.createElement("div");
    this.editor = editor;
    editor.setAttribute("role", "dialog");
    editor.setAttribute("aria-label", "Color limits");
    editor.style.cssText = "position:absolute;right:10px;top:20px;z-index:5;display:grid;gap:10px;padding:14px;background:white;color:#172134;border:1px solid #9baab5;border-radius:5px;box-shadow:0 3px 15px #0003;font:14px system-ui";
    const limits = Array.from(this.view.color_limits()), inputs = [], outputs = [];
    for (const [i, name] of ["Minimum value", "Maximum value"].entries()) {
      const label = document.createElement("label"), input = document.createElement("input"), output = document.createElement("output");
      label.textContent = name + " ";
      input.type = "range";
      input.setAttribute("aria-label", name);
      const logarithmic = this.spec.sky?.paper_style;
      input.min = String(logarithmic ? limits[0] / 10 : Math.min(0, limits[0] * 2));
      input.max = String(logarithmic ? limits[1] * 2 : Math.max(30, limits[1] * 2));
      input.step = logarithmic ? String(limits[0] / 10) : "0.1";
      input.value = String(limits[i]);
      output.value = String(limits[i]);
      input.style.display = "block";
      label.append(input, output);
      editor.append(label);
      inputs.push(input);
      outputs.push(output);
    }
    const change = () => {
      const low = Number(inputs[0].value), high = Number(inputs[1].value);
      outputs[0].value = String(low);
      outputs[1].value = String(high);
      if (high > low) {
        this.colorOverride = [low, high];
        this.setSpec(this.spec);
      }
    };
    inputs.forEach((input) => input.oninput = change);
    const done = document.createElement("button");
    done.textContent = "Done";
    done.onclick = () => {
      editor.remove();
      this.editor = void 0;
    };
    editor.append(done);
    stage.append(editor);
    inputs[1].focus();
  }
  reset() {
    this.viewport.reset();
    this.draw();
  }
  schedule() {
    cancelAnimationFrame(this.pending);
    this.pending = requestAnimationFrame(() => this.draw());
  }
  draw() {
    const style = getComputedStyle(this.root);
    const width = Math.max(this.spec.compact_axes ? 150 : 260, Math.min(1600, this.root.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight)));
    this.canvas.style.width = width + "px";
    this.canvas.style.height = this.height + "px";
    this.rect = Array.from(this.view.render_plot(this.specJSON, width, this.height, Math.min(devicePixelRatio || 1, 2), this.viewport.bounds()));
    this.colorButton.hidden = !this.spec.field && !this.spec.sky;
    Object.assign(this.colorButton.style, { left: this.rect[0] + this.rect[2] + 8 + "px", top: this.rect[1] + "px", width: "28px", height: this.rect[3] + "px" });
    this.canvas.setAttribute("aria-label", `${this.spec.ylabel} versus ${this.spec.xlabel}`);
    this.root.dataset.renderer = "rustplotlib-wasm-series";
    this.root.dataset.viewBounds = JSON.stringify(Array.from(this.viewport.bounds()));
    this.root.dataset.seriesCount = String(this.spec.series.length);
    this.root.dataset.sampleCount = String(this.spec.series.reduce((n, s) => n + s.points.length, 0));
  }
  dispose() {
    this.unbind();
    this.editor?.remove();
    this.observer.disconnect();
    cancelAnimationFrame(this.pending);
    this.view.free();
    this.viewport.free();
    this.root.replaceChildren();
  }
};

// web/health.mjs
function monitorHealth(ops, packet, now = Date.now() / 1e3) {
  const unknown = (label, detail) => ({ label, state: "unknown", detail });
  const opsTime = Date.parse(ops?.generated_utc) / 1e3, opsFresh = Number.isFinite(opsTime) && now - opsTime >= -60 && now - opsTime < 1800;
  let disk = unknown("Disks", "Awaiting a current disk report"), receiver = unknown("Receiver", "Awaiting a current service report"), phase = unknown("Phases", "Awaiting a current watchdog check");
  if (opsFresh) {
    const disks = ops.disks || [], critical = disks.filter((d) => d.critical || d.used_percent >= 95), warning = disks.filter((d) => d.warning || d.used_percent >= 80);
    const worst = [...disks].filter((d) => Number.isFinite(d.used_percent)).sort((a, b) => b.used_percent - a.used_percent)[0];
    disk = { label: "Disks", state: critical.length ? "bad" : disks.some((d) => d.error) || !disks.length ? "unknown" : warning.length ? "warn" : "ok", detail: worst ? `${worst.path.replace("/media/", "")}: ${worst.used_percent.toFixed(1)}% \xB7 ${(worst.free_bytes / 2 ** 30).toFixed(0)} GiB free` : "Disk measurements unavailable" };
    const services = ops.services || [], failed = services.filter((s) => s.active_state !== "active");
    receiver = { label: "Receiver", state: failed.length ? "bad" : services.length ? "ok" : "unknown", detail: failed.length ? failed.map((s) => s.name.replace("pansy-", "").replace(".service", "") + ": " + s.active_state).join(", ") : "Acquisition and processing services active" };
    const p = ops.phase_health;
    if (p && Number.isFinite(p.checked_unix_s) && now - p.checked_unix_s >= -60 && now - p.checked_unix_s < 900 && typeof p.ok === "boolean") phase = { label: "Phases", state: p.ok ? "ok" : "bad", detail: p.reason };
    else if (p) phase = unknown("Phases", p.ok == null ? p.reason : "Last watchdog phase result is over 15 minutes old");
  }
  const source = packet?.generated_unix_s, raw = packet?.freshness?.Raw;
  if (Number.isFinite(source) && now - source < 1800 && now - source >= -60 && Number.isFinite(raw) && source - raw > 600) receiver = { label: "Receiver", state: "bad", detail: `Raw recording stalled: ${Math.round((source - raw) / 60)} min behind at source` };
  else if (receiver.state === "ok" && (!Number.isFinite(source) || now - source >= 1800 || !Number.isFinite(raw))) receiver = unknown("Receiver", "Services active; current raw-recording health unconfirmed");
  const ages = Object.values(packet?.freshness || {}).filter(Number.isFinite).map((t) => Math.max(0, source - t));
  const processing = Number.isFinite(source) && now - source < 1800 && ages.length ? { label: "Processing", state: Math.max(...ages) >= 43200 ? "bad" : "ok", detail: `Largest source lag: ${(Math.max(...ages) / 3600).toFixed(1)} h \xB7 red at 12 h` } : unknown("Processing", "Awaiting current source-stage ages");
  const items = [disk, receiver, phase, processing];
  return { items, state: items.some((s) => s.state === "bad") ? "bad" : items.some((s) => s.state === "unknown") ? "unknown" : items.some((s) => s.state === "warn") ? "warn" : "ok" };
}

// web/monitor_data.mjs?v=restore-2
var colors = ["#0057d9", "#e52521", "#00872f", "#9b19be", "#ef8a00", "#009eaa", "#a44d00", "#202020"];
function chart(series, xlabel, ylabel, { origin, bounds } = {}) {
  const points = series.flatMap((s) => s.points).filter((p) => p.every((v) => v !== null && Number.isFinite(v)));
  if (!points.length && !bounds) throw Error(`No numeric observations for ${ylabel}`);
  if (!bounds) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const [x, y] of points) {
      x0 = Math.min(x0, x);
      x1 = Math.max(x1, x);
      y0 = Math.min(y0, y);
      y1 = Math.max(y1, y);
    }
    const dx = Math.max((x1 - x0) * 0.025, 1e-5), dy = Math.max((y1 - y0) * 0.1, Math.abs(y1) * 0.01, 1e-5);
    bounds = [x0 - dx, y0 - dy, x1 + dx, y1 + dy];
  }
  return { bounds, xlabel, ylabel, series, ...origin !== void 0 ? { utc_origin_seconds: origin } : {} };
}
function zenithTemperature(model) {
  const d = model.noise_model_data, fits = model.noise_zenith_model_status;
  if (!d?.times_h?.length || !fits || fits.length !== 7) throw Error("Waiting for the zenith-only temperature calibration");
  const series = [];
  fits.forEach((fit, ch) => {
    const gain = fit.power_per_kelvin;
    if (!(gain > 0) || !Number.isFinite(gain) || !Number.isFinite(fit.receiver_temp_k)) return;
    series.push({
      color: colors[ch],
      line: false,
      radius: 1.5,
      points: d.times_h.flatMap((t, i) => {
        if (model.noise_model_origin_unix_s + t * 3600 < model.noise_model_observation_stop_unix_s - 86400) return [];
        const p = d.noise_power[i]?.[0]?.[ch];
        return [[t, p > 0 && Number.isFinite(p) ? p / gain : null]];
      })
    });
  });
  fits.forEach((fit, ch) => {
    if (!(fit.power_per_kelvin > 0) || !Number.isFinite(fit.power_per_kelvin) || !Number.isFinite(fit.receiver_temp_k)) return;
    series.push({
      name: `RX ${ch}`,
      color: colors[ch],
      line: true,
      radius: 0,
      line_width: 2.4,
      points: d.times_h.flatMap((t, i) => {
        if (model.noise_model_origin_unix_s + t * 3600 < model.noise_model_observation_stop_unix_s - 86400) return [];
        const sky = d.sky_temperature_k?.[i]?.[0];
        return [[t, Number.isFinite(sky) && sky >= 0 ? sky + fit.receiver_temp_k : null]];
      })
    });
  });
  return chart(series, "Time (UTC)", "Zenith system noise temperature (K)", { origin: model.noise_model_origin_unix_s });
}
function fitCharts(packet) {
  const fits = packet.fits || [], origin = packet.generated_unix_s - 24 * 3600;
  const bins = new Array(24).fill(0);
  for (const row of fits) {
    const i = Math.floor((row[0] - origin) / 3600);
    if (i >= 0 && i < 24) bins[i]++;
  }
  const counts = chart([{
    color: colors[0],
    name: "Fitted meteors / hour",
    line: true,
    radius: 2,
    points: bins.map((n, i) => [i + 0.5, n])
  }], "Time (UTC)", "Fitted meteors per hour", { origin });
  const speed = chart([{
    color: colors[0],
    line: false,
    radius: 1.4,
    points: fits.map((r) => [(r[0] - origin) / 3600, r[1]])
  }], "Time (UTC)", "Meteor speed (km/s)", { origin, ...!fits.length ? { bounds: [0, 0, 24, 80] } : {} });
  const radiant = {
    ...chart([], "Solar-centered ecliptic longitude (deg)", "Ecliptic latitude (deg)", { bounds: [-180, -90, 180, 90] }),
    sky: { lonlat: fits.filter((r) => Number.isFinite(r[3]) && Number.isFinite(r[4])).map((r) => [r[3], r[4]]), nside: 32, central_longitude: 270, west_positive: true, paper_style: true }
  };
  return { counts, speed, radiant };
}
function detectionHistory(packet) {
  const rows = packet.daily_counts;
  if (!Array.isArray(rows) || !rows.length) throw Error("No historical detection counts available");
  let previous = -Infinity, total = 0;
  const origin = Date.parse(rows[0][0] + "T00:00:00Z") / 1e3;
  const points = [];
  for (const [day, count] of rows) {
    const epoch = Date.parse(day + "T00:00:00Z") / 1e3;
    if (!Number.isFinite(epoch) || epoch <= previous || !Number.isSafeInteger(count) || count < 0) throw Error("Invalid historical detection counts");
    if (epoch - previous > 86400) points.push([(epoch - origin) / 3600, null]);
    points.push([(epoch - origin) / 3600 + 12, count]);
    previous = epoch;
    total += count;
  }
  if (total !== packet.total_detections) throw Error("Historical total does not match daily counts");
  const spec = chart([{ color: "#0f766e", line: true, radius: 1.4, points }], "Date (UTC)", "Meteor detections per day", { origin });
  spec.bounds[1] = 0;
  return { spec, total, first: rows[0][0], last: rows.at(-1)[0], days: rows.length };
}
function phaseChart(packet) {
  const rows = packet.phase || [], origin = packet.generated_unix_s - 86400;
  const spec = chart(
    Array.from({ length: 8 }, (_, ch) => ({
      name: ch === 7 ? "TX ref" : `RX ${ch}`,
      color: colors[ch],
      line: true,
      radius: 2.2,
      line_width: 2.2,
      points: rows.flatMap((row, i) => {
        const p = [(row[0] - origin) / 3600, row[ch + 1] ?? null], previous = rows[i - 1];
        return previous && Math.abs(row[ch + 1] - previous[ch + 1]) > 180 ? [[p[0], null], p] : [p];
      })
    })),
    "Time (UTC)",
    "Relative phase (deg)",
    { origin }
  );
  spec.bounds = [0, spec.bounds[1] - 2, 24, spec.bounds[3] + 2];
  return spec;
}
function rawChart(raw, ch) {
  const channel = raw.channels[ch];
  return { ...chart(
    ["real", "imag"].map((component, i) => ({
      color: colors[i],
      line: true,
      radius: 0,
      points: channel[component].map((v, n) => [n * raw.sample_step_us, v])
    })),
    "Time (\xB5s)",
    ch === 7 ? "TX reference \xB7 ADC" : `RX ${ch} \xB7 ADC`
  ), compact_axes: true, hide_x_labels: ch < 6, panel_label: ch === 7 ? "TX ref \xB7 ADC" : `RX ${ch} \xB7 ADC` };
}
function latencyChart(packet, now = packet.generated_unix_s) {
  const names = ["Raw", "TX", "Matched filter", "Detections", "Cuts", "Modes", "Fits"];
  const labels = ["Raw", "TX", "MF", "Events", "Cuts", "Modes", "Fits"];
  const series = names.flatMap((name, i) => {
    const t = packet.freshness?.[name];
    if (!Number.isFinite(t)) return [];
    const age2 = Math.max(0, now - t) / 60, healthy = age2 < 12 * 60;
    return [{ color: healthy ? "#138a38" : "#d32626", line: false, points: [[i, age2]] }];
  });
  const max = Math.max(1, ...series.map((s) => s.points[0][1] * 1.15));
  return { ...chart(series, "Processing stage", "Latest sample age (min)", { bounds: [-0.6, 0, 6.6, max] }), bars: true, categories: labels };
}
function meteorCharts(m) {
  const series = m.seconds, mean = series.reduce((a, b) => a + b, 0) / series.length, out = {};
  ["east_km", "north_km", "up_km"].forEach((name, i) => {
    const points = series.map((t, j) => [t, m[name][j]]), err = m.residual_std_km?.[i];
    const traces = [{ color: colors[0], line: false, radius: 2.5, points, errors: Number.isFinite(err) ? points.map(() => 2 * err) : [] }];
    if (m.r0_km && m.v0_km_s) traces.push({ color: "#e32626", line: true, radius: 0, points: series.map((t) => [t, m.r0_km[i] + m.v0_km_s[i] * (t - mean)]) });
    const spec = chart(traces, "Time since first echo (s)", ["East (km)", "North (km)", "Up (km)"][i]);
    if (Number.isFinite(err)) {
      spec.bounds[1] -= 2 * err;
      spec.bounds[3] += 2 * err;
    }
    out[["east", "north", "up"][i]] = spec;
  });
  const height = m.up_km.reduce((a, b) => a + b, 0) / m.up_km.length, extent = height * Math.tan(20 * Math.PI / 180) * 1.04;
  const footprints = [[0, 0], [0, 10], [90, 10], [180, 10], [270, 10]].map(([az, za]) => {
    const a = az * Math.PI / 180, z = za * Math.PI / 180, b = 10 * Math.PI / 180;
    const d = [Math.sin(z) * Math.sin(a), Math.sin(z) * Math.cos(a), Math.cos(z)], e = [Math.cos(a), -Math.sin(a), 0], q = [Math.cos(z) * Math.sin(a), Math.cos(z) * Math.cos(a), -Math.sin(z)];
    return { color: "#8b969f", line: true, radius: 0, line_width: 0.6, fill: "#00000013", points: Array.from({ length: 97 }, (_, i) => {
      const p = i * 2 * Math.PI / 96, u = d.map((v, j) => Math.cos(b) * v + Math.sin(b) * (Math.cos(p) * e[j] + Math.sin(p) * q[j]));
      return [height * u[0] / u[2], height * u[1] / u[2]];
    }) };
  });
  out.ground = { ...chart([...footprints, { color: colors[0], line: false, radius: 2.5, points: series.map((t, i) => [m.east_km[i], m.north_km[i]]) }], "East (km)", "North (km)", { bounds: [-extent, -extent, extent, extent] }), equal_aspect: true };
  out.signal = chart([{ color: colors[0], line: false, radius: 2, points: series.map((t, i) => [t, m.snr_db[i]]) }], "Time since first echo (s)", "SNR (dB)");
  if (m.doppler_km_s) out.doppler = chart([{ color: "#148d28", line: false, radius: 3, points: series.map((t, i) => [t, m.doppler_km_s[i]]) }], "Time since first echo (s)", "Measured Doppler (km/s)");
  else if (m.match_function) out.doppler = chart([{ color: "#148d28", line: false, radius: 3, points: series.map((t, i) => [t, m.match_function[i]]) }], "Time since first echo (s)", "Match function");
  if (m.detection_trace) {
    const d = m.detection_trace;
    out.signal = chart([{ color: colors[0], line: false, radius: 2.5, points: d.seconds.map((t, i) => [t, d.range_km[i]]) }], "Event time (s)", "Detected range (km)");
    if (!m.doppler_km_s) out.doppler = chart([{ color: "#148d28", line: false, radius: 2.5, points: d.seconds.map((t, i) => [t, d.doppler_km_s[i]]) }], "Event time (s)", "Measured Doppler (km/s)");
  }
  if (m.range_time) {
    const r = m.range_time;
    out.signal = { ...chart([], "Time since first echo (s)", "Range (km)", { bounds: [Math.min(...r.seconds), Math.min(...r.range_km), Math.max(...r.seconds), Math.max(...r.range_km)] }), field: { x: axisEdges(r.seconds), y: axisEdges(r.range_km), values: r.snr_db.flat(), limits: [0, 20], label: "SNR (dB)", palette: "turbo" } };
  }
  return out;
}
var axisEdges = (values) => [values[0] - (values[1] - values[0]) / 2, ...values.slice(1).map((v, i) => (v + values[i]) / 2), values.at(-1) + (values.at(-1) - values.at(-2)) / 2];
function rtiChart(manifest2) {
  if (manifest2.schema === "pansy_zenith_display_v1") {
    const nx = manifest2.x.length - 1, values = new Array(nx * (manifest2.y.length - 1)).fill(null);
    for (const [c, r, v] of manifest2.cells) values[r * nx + c] = v;
    return { ...chart([], "Time (UTC)", "Zenith altitude (km)", { origin: manifest2.axis_start_us / 1e6, bounds: [0, 50, 24, 120] }), field: { x: manifest2.x, y: manifest2.y, values, limits: [0, 13], palette: "plasma", label: "SNR (dB)", missing_value: 0 } };
  }
  const data = rtiData(manifest2)[0];
  return { ...chart([], "Time (UTC)", "Zenith altitude (km)", { origin: manifest2.axis_start_us / 1e6, bounds: [0, 50, 24, 120] }), field: { x: Array.from(data.x), y: Array.from(data.y), values: Array.from(data.z, (v) => Number.isFinite(v) ? v : null), limits: [0, 13], palette: "plasma", label: "SNR (dB)", missing_value: 0 } };
}
function rtiData(manifest2) {
  const frames = [...manifest2.frame_packets || []].sort((a, b) => a.start_us - b.start_us);
  const geom = manifest2.geometry, first = manifest2.axis_start_us, nr = geom.slant_range_km.length;
  if (!frames.length) throw Error("No PMSE mode summaries have arrived for this UTC day");
  const columns = [], edges = [];
  for (const f of frames) {
    const left = Math.max(first, f.start_us), right = Math.min(manifest2.axis_stop_us, f.stop_us);
    if (right <= left) continue;
    if (edges.length && left < edges.at(-1)) throw Error("Overlapping PMSE intervals");
    if (edges.length && left > edges.at(-1)) {
      columns.push(null);
      edges.push(left);
    }
    if (!edges.length) edges.push(left);
    columns.push(f);
    edges.push(right);
  }
  const x = Float32Array.from(edges, (t) => (t - first) / 36e8), nx = columns.length;
  const axisEdges2 = (values) => Float32Array.from([
    values[0] - (values[1] - values[0]) / 2,
    ...values.slice(1).map((v, i) => (v + values[i]) / 2),
    values.at(-1) + (values.at(-1) - values.at(-2)) / 2
  ]);
  return Array.from({ length: 5 }, (_, beam) => {
    const z = new Float32Array(nx * nr).fill(NaN);
    columns.forEach((f, c) => {
      if (!f) return;
      f.index.forEach(([b, bin2, r], i) => {
        if (b !== beam || r < 0 || r >= nr || !Number.isFinite(f.snr_db[i])) return;
        const cell = r * nx + c;
        z[cell] = Number.isNaN(z[cell]) ? f.snr_db[i] : Math.max(z[cell], f.snr_db[i]);
      });
    });
    return { x, y: axisEdges2(geom.altitude_km[beam]), z };
  });
}
function bin(edges, value) {
  if (!(value >= edges[0] && value < edges.at(-1))) return -1;
  let lo = 0, hi = edges.length - 1;
  while (hi - lo > 1) {
    const mid = lo + hi >> 1;
    if (edges[mid] <= value) lo = mid;
    else hi = mid;
  }
  return lo;
}
function detectionField(d, selected) {
  const nx = d.x.length - 1, nr = d.y.length - 1, values = new Array(nx * nr).fill(null);
  const peaks = /* @__PURE__ */ new Map(), saved = /* @__PURE__ */ new Map(), groups = [];
  for (const b of d.beams) {
    if (selected !== "all" && String(b.beam) !== selected) continue;
    const beam = /* @__PURE__ */ new Map();
    peaks.set(b.beam, beam);
    for (let c = 0; c < nx; c++) if (b.coverage[c]) {
      for (let r = 0; r < nr; r++) values[r * nx + c] = d.display_floor_db;
    }
    for (const [c, r, v] of b.cells) {
      const i = r * nx + c;
      values[i] = Math.max(values[i] ?? d.display_floor_db, v);
      beam.set(i, v);
    }
  }
  for (const [index, track] of d.published_tracks.entries()) {
    const id = index + 1, indices = /* @__PURE__ */ new Set();
    for (const [time, range, beam] of track) {
      const c = bin(d.x, time), r = bin(d.y, range);
      if (c < 0 || r < 0) continue;
      const i = r * nx + c, v = peaks.get(beam)?.get(i);
      if (v === void 0) continue;
      if (!saved.has(i)) saved.set(i, /* @__PURE__ */ new Map());
      const members = saved.get(i);
      members.set(id, Math.max(members.get(id) ?? -Infinity, v));
      indices.add(i);
    }
    if (indices.size) groups.push({ id, size: indices.size });
  }
  const cells = Array.from(saved, ([i, members]) => [i % nx, Math.floor(i / nx), Array.from(members)]);
  return { values, cells, groups };
}
var groupColors = ["#005bff", "#e33a00", "#00865a", "#8c20e0", "#c17b00", "#0088b0", "#c8004d", "#526d00"];
var groupColor = (id) => groupColors[id - 1] ?? "hsl(" + (id * 137.508 % 360).toFixed(2) + " 96% 38%)";
var overlapColor = "#ff00de";
function groupBounds({ x, y }, cells, id) {
  let left = Infinity, right = -Infinity, bottom = Infinity, top = -Infinity;
  for (const [c, r, members] of cells) {
    if (!members.some(([n]) => n === id)) continue;
    left = Math.min(left, x[c]);
    right = Math.max(right, x[c + 1]);
    bottom = Math.min(bottom, y[r]);
    top = Math.max(top, y[r + 1]);
  }
  if (!Number.isFinite(left)) return null;
  function interval(edges, lo, hi, min) {
    const span = edges.at(-1) - edges[0], mid = ((lo + hi) / 2 - edges[0]) / span;
    const width = Math.min(1, Math.max(min, 2 * (hi - lo), 10 * (edges[1] - edges[0])) / span);
    const start = Math.max(0, Math.min(1 - width, mid - width / 2));
    return [start, start + width];
  }
  const [x0, x1] = interval(x, left, right, 2 / 3600), [y0, y1] = interval(y, bottom, top, 8);
  return [x0, y0, x1, y1];
}
var detectionScale = [[5, [0, 191, 216]], [15, [0, 91, 255]], [25, [157, 0, 209]], [35, [224, 0, 45]], [40, [255, 101, 0]]];
function detectionColor(db) {
  for (let i = 1; i < detectionScale.length; i++) {
    const [a, left] = detectionScale[i - 1], [b, right] = detectionScale[i];
    if (db <= b || i === detectionScale.length - 1) {
      const t = Math.max(0, Math.min(1, (db - a) / (b - a)));
      return "rgb(" + left.map((v, j) => Math.round(v + (right[j] - v) * t)).join(",") + ")";
    }
  }
}

// web/monitor.js
var updateShowers;
var $ = (id) => document.getElementById(id);
var plots = /* @__PURE__ */ new Map();
var pending = /* @__PURE__ */ new Map();
var telemetry;
var operations;
var rti;
var chosenDay = "";
var manifest;
var followLive = true;
var cardControls = /* @__PURE__ */ new Map();
var plotHeight = (id) => id.startsWith("raw-") ? Number(id.slice(4)) < 6 ? 105 : 132 : id === "meteorPositions" ? 550 : id === "detectionOriginal" ? 440 : id === "meteorGround" ? 280 : id.startsWith("meteor") ? 220 : ["rti", "processing"].includes(id) ? 255 : id === "speed" ? 275 : 300;
var rtiRetry;
var checkingTelemetry = false;
var telemetryError = "";
var utc = (t) => new Date(t * 1e3).toISOString().replace("T", " ").slice(0, 19) + " UTC";
function message(id, text) {
  $(id).textContent = text;
}
function freshness() {
  if (!telemetry || !Number.isFinite(telemetry.generated_unix_s)) return;
  const mf = telemetry.freshness?.["Matched filter"];
  const age2 = Date.now() / 1e3 - telemetry.generated_unix_s, raw = telemetry.freshness?.Raw, rawAge = Date.now() / 1e3 - raw;
  message("freshness", `Source telemetry ${utc(telemetry.generated_unix_s)} \xB7 raw voltage ${Number.isFinite(rawAge) ? Math.max(0, rawAge).toFixed(0) + " s old" : "unavailable"}${Number.isFinite(mf) ? " \xB7 matched filter through " + utc(mf) : ""}${age2 > 1800 ? " \xB7 telemetry delayed" : ""}${checkingTelemetry ? " \xB7 checking for updates\u2026" : ""}${telemetryError ? " \xB7 " + telemetryError : ""}`);
  $("freshness").classList.toggle("stale", !!telemetryError || age2 > 1800 || !Number.isFinite(raw) || rawAge > 600);
}
function snapshot(name) {
  try {
    return JSON.parse(sessionStorage.getItem("pansy-monitor-v2:" + name) || "null");
  } catch {
    return null;
  }
}
function saveSnapshot(name, data) {
  try {
    sessionStorage.setItem("pansy-monitor-v2:" + name, JSON.stringify(data));
  } catch {
  }
}
async function json(url) {
  const controller = new AbortController(), timer = setTimeout(() => controller.abort(), 3e4);
  try {
    const response = await fetch(url, { cache: "no-cache", signal: controller.signal });
    if (!response.ok) throw Object.assign(Error(`HTTP ${response.status}`), { status: response.status });
    return await response.json();
  } finally {
    clearTimeout(timer);
  }
}
async function draw(id, spec) {
  const height = plotHeight(id), controls = cardControls.get($(id).closest(".card"));
  if (!plots.has(id)) {
    if (!pending.has(id)) pending.set(id, InteractiveSeriesPlot.mount($(id), spec, { height, controls }).then((p) => {
      if (id === "detectionOriginal") attachSavedCells(p);
      plots.set(id, p);
      return p;
    }).finally(() => pending.delete(id)));
    await pending.get(id);
  }
  plots.get(id).setSpec(spec);
}
async function attempt(id, fn) {
  try {
    await fn();
    $(id).classList.remove("error");
  } catch (error) {
    if (!plots.has(id) && !$(id).querySelector("canvas")) message(id, `Awaiting data: ${error.message}`);
    console.warn(id, error);
  }
}
function table(root, headers, rows) {
  const t = document.createElement("table"), head = document.createElement("tr");
  headers.forEach((s) => {
    const th = document.createElement("th");
    th.textContent = s;
    head.append(th);
  });
  t.append(head);
  for (const row of rows) {
    const tr = document.createElement("tr");
    row.forEach((s) => {
      const td = document.createElement("td");
      td.textContent = s;
      tr.append(td);
    });
    t.append(tr);
  }
  root.replaceChildren(t);
}
async function refreshNoise() {
  try {
    message("noiseStatus", "Loading receiver temperatures\u2026");
    let model;
    try {
      model = await json("/rvd/data/monitor-noise.json");
      if (!model.noise_model_data?.sky_temperature_k) model = await json("/rvd/data/sky-noise/status.json");
    } catch (error) {
      if (error.status !== 404) throw error;
      model = await json("/rvd/data/sky-noise/status.json");
    }
    await draw("noiseTemperature", zenithTemperature(model));
    const fits = model.noise_zenith_model_status;
    table($("noiseFits"), ["Receiver", "Zenith fitted Trec (K)", "Fit RMS", "Calibration status"], fits.map((f, ch) => [
      `RX ${ch}`,
      Number.isFinite(f.receiver_temp_k) ? f.receiver_temp_k.toFixed(0) : "Unavailable",
      Number.isFinite(f.fractional_rms) ? (100 * f.fractional_rms).toFixed(1) + "%" : "\u2014",
      f.status
    ]));
    const age2 = Date.now() / 1e3 - model.noise_model_observation_stop_unix_s;
    message("noiseStatus", `Zenith only \xB7 measured system temperature, not receiver offset \xB7 observations through ${utc(model.noise_model_observation_stop_unix_s)}${age2 > 3600 ? " \xB7 source data delayed" : ""}`);
  } catch (error) {
    message("noiseStatus", `Temperature refresh delayed: ${error.message}. Last successful plot is retained.`);
  }
}
async function refreshRTI() {
  try {
    if (!rti) {
      const cached = snapshot("overview");
      if (cached) {
        try {
          await draw("rti", rtiChart(cached));
          rti = plots.get("rti");
          message("pmseStatus", `${cached.selected_day} \xB7 source spectra through ${utc(cached.latest_mode_us / 1e6)} \xB7 checking for updates\u2026`);
        } catch {
        }
      }
    }
    let latest;
    try {
      latest = await json("/rvd/data/monitor-overview.json");
    } catch {
      latest = await json("/rvd/data/manifest.json");
    }
    const days = latest.available_days || [];
    if (followLive || !chosenDay || !days.includes(chosenDay)) chosenDay = days.at(-1) || latest.selected_day;
    $("day").replaceChildren(...days.map((day) => {
      const option = document.createElement("option");
      option.value = day;
      option.textContent = day;
      return option;
    }));
    $("day").value = chosenDay;
    const data = latest.selected_day === chosenDay ? latest : await json(`/rvd/data/days/${chosenDay}.json`);
    if (!(data.frame_count || data.frame_packets?.length)) throw Error("No completed mesosphere modes available");
    manifest = data;
    if (data.schema === "pansy_zenith_display_v1") saveSnapshot("overview", data);
    await draw("rti", rtiChart(data));
    rti = plots.get("rti");
    clearTimeout(rtiRetry);
    message("pmseStatus", `${chosenDay} \xB7 ${data.frame_count ?? data.frame_packets.length} completed modes \xB7 source spectra through ${utc(data.latest_mode_us / 1e6)}`);
  } catch (error) {
    message("pmseStatus", `PMSE refresh delayed: ${error.message}. Last successful plot is retained.`);
    if (!rti) {
      clearTimeout(rtiRetry);
      rtiRetry = setTimeout(() => void refreshRTI(), 1e4);
    }
  }
}
function renderRaw() {
  if (!telemetry?.raw) return;
  return Promise.all(telemetry.raw.channels.map((_, ch) => attempt(`raw-${ch}`, () => draw(`raw-${ch}`, rawChart(telemetry.raw, ch)))));
}
async function renderTelemetry(data, checking = false) {
  telemetry = data;
  checkingTelemetry = checking;
  freshness();
  renderHealth();
  const fits = fitCharts(data);
  for (const [id, select] of [["counts", "counts"], ["speed", "speed"], ["radiant", "radiant"]]) await attempt(id, () => draw(id, fits[select]));
  if (plots.has("radiant")) await attempt("showerInfo", () => {
    updateShowers ??= showerOverlay(plots.get("radiant"), iau_showers_default);
    updateShowers(data.generated_unix_s);
  });
  await attempt("phase", () => draw("phase", phaseChart(data)));
  if (data.meteor) {
    const m = data.meteor;
    message("meteorStatus", utc(m.time_unix_s));
    const views = meteorCharts(m), ids = { east: "meteorEast", north: "meteorNorth", up: "meteorUp", ground: "meteorGround", signal: "meteorSignal", doppler: "meteorDoppler" };
    for (const [key2, spec] of Object.entries(views)) await attempt(ids[key2], () => draw(ids[key2], spec));
    const speed = m.v0_km_s ? Math.hypot(...m.v0_km_s).toFixed(1) + " km/s \xB7 " : "";
    message("meteorDetail", speed + (m.residual_std_km ? "Blue: measured points, error bars \xB12 residual RMS \xB7 red: saved straight-line fit. " : "") + (m.range_time ? "" : m.detection_trace ? "Range and Doppler show saved upstream detected peaks; the full range\u2013time field appears after the next fitted event." : "This legacy fit lacks range\u2013time and measured-Doppler arrays; showing the available SNR and match-function diagnostics."));
  }
  if (data.raw) {
    message("rawStatus", `${utc(data.raw.start_unix_s)} \xB7 ${data.raw.units}`);
    await renderRaw();
  } else message("rawStatus", `Raw trace unavailable: ${data.errors?.raw || "no sample yet"}`);
  await attempt("processing", () => draw("processing", latencyChart(data)));
  if (!document.body.dataset.primaryReadyMs) document.body.dataset.primaryReadyMs = String(Math.round(performance.now()));
}
async function refreshTelemetry() {
  checkingTelemetry = true;
  freshness();
  const incoming = json("./monitor-data.json").then((data) => ({ data })).catch((error) => ({ error }));
  try {
    if (!telemetry) {
      const cached = snapshot("telemetry");
      if (cached) {
        try {
          await renderTelemetry(cached, true);
        } catch {
        }
      }
    }
    const { data, error } = await incoming;
    if (error) throw error;
    telemetryError = "";
    await renderTelemetry(data);
    saveSnapshot("telemetry", data);
  } catch (error) {
    telemetryError = `Refresh delayed: ${error.message}`;
    checkingTelemetry = false;
    if (telemetry) freshness();
    else message("freshness", `Telemetry refresh delayed: ${error.message}.`);
    $("freshness").classList.add("stale");
  }
}
async function refreshOperations() {
  try {
    const ops = await json("./ops_status.json");
    operations = ops;
    renderHealth();
    message("operationsStatus", `Source service report ${ops.generated_utc}`);
    const services = ops.services.map((s) => {
      const node = document.createElement("span");
      node.className = "service" + (s.active_state === "active" ? "" : " bad");
      node.textContent = s.name.replace("pansy-", "").replace(".service", "") + ": " + s.active_state;
      return node;
    });
    $("serviceStatus").replaceChildren(...services);
    const inactive = ops.services.filter((s) => s.active_state !== "active").length;
    message("healthSummary", inactive ? `${inactive} services not active` : "all services active");
    $("healthSummary").className = inactive ? "bad" : "ok";
    table($("diskStatus"), ["Disk", "Used", "Free (GiB)", "Health"], ops.disks.map((d) => [d.path, d.used_percent?.toFixed(1) + "%", d.free_bytes == null ? "Unavailable" : (d.free_bytes / 2 ** 30).toFixed(1), d.error ? "Unknown" : d.critical ? "CRITICAL \u226595%" : d.warning ? "Warning \u226580%" : "OK"]));
  } catch (error) {
    message("operationsStatus", `Operations refresh delayed: ${error.message}`);
  }
}
var lastBackup = snapshot("backup");
var priorBackup;
var stamp = (iso) => Number.isFinite(Date.parse(iso)) ? utc(Date.parse(iso) / 1e3) : "Unavailable";
function renderBackup(backup) {
  const channels = backup.channels || [], summary = transferSummary(backup, priorBackup);
  message("transferSummary", summary.text);
  $("transferSummary").parentElement.classList.toggle("warning", summary.warning);
  $("transferChannels").replaceChildren(...channels.map((c) => {
    const item = document.createElement("div"), label = document.createElement("strong"), status = document.createElement("span");
    label.textContent = { simple_meteor_fit: "Fits", cut: "Cutouts", tx: "TX" }[c.channel] || c.channel;
    status.textContent = age(c.newest_entry_utc) + " old";
    item.title = stamp(c.newest_entry_utc) + " \xB7 " + transferState(c);
    item.className = Number(c.last_rsync_exit_code ?? c.last_recorded_rsync_exit_code) > 0 ? "failed" : "";
    item.append(label, status);
    return item;
  }));
  const description = document.createElement("p");
  description.textContent = "Latest metadata records on Revontuli \xB7 report " + stamp(backup.generated_utc) + ". Record times refer to observations. A running process alone does not confirm delivery.";
  const remote = document.createElement("div"), mirror = document.createElement("div");
  remote.className = mirror.className = "table-wrap";
  $("backupStatus").replaceChildren(description, remote, mirror);
  table(remote, ["Channel", "Newest on Revontuli", "Data age", "Last attempt ended", "Result / current activity"], channels.map((c) => [c.channel, stamp(c.newest_entry_utc), age(c.newest_entry_utc), stamp(c.last_rsync_finished), transferState(c)]));
  table(mirror, ["Channel", "Newest on URDR", "Data age"], (backup.local_mirror?.channels || []).map((c) => [c.channel, stamp(c.mirror_newest_entry_utc), age(c.mirror_newest_entry_utc)]));
}
async function refreshBackup() {
  try {
    const backup = await json("./status.json");
    if (lastBackup?.generated_utc !== backup.generated_utc) priorBackup = lastBackup;
    lastBackup = backup;
    saveSnapshot("backup", backup);
    renderBackup(backup);
  } catch (error) {
    if (lastBackup) renderBackup(lastBackup);
    $("transferSummary").parentElement.classList.add("warning");
    message("transferSummary", "Transfer report unavailable \xB7 " + error.message + (lastBackup ? " \xB7 showing last report from " + stamp(lastBackup.generated_utc) : ""));
  }
}
async function refreshHistory() {
  try {
    const packet = await json("./detections_daily.json"), history = detectionHistory(packet);
    await draw("detectionHistory", history.spec);
    message("historyStatus", `${history.total.toLocaleString("en-US")} total meteor detections \xB7 ${history.first}\u2013${history.last} UTC \xB7 ${history.days} reported days \xB7 updated ${packet.generated_utc.replace("T", " ").replace(/\.\d+\+00:00$/, " UTC")}`);
  } catch (error) {
    message("historyStatus", `Historical counts refresh delayed: ${error.message}. Last successful plot is retained.`);
  }
}
for (let ch = 0; ch < 8; ch++) {
  const root = document.createElement("div");
  root.id = `raw-${ch}`;
  root.className = "plot";
  $("rawVoltage").append(root);
}
var lastHealth = "";
function renderHealth() {
  const health = monitorHealth(operations, telemetry);
  const key2 = JSON.stringify(health);
  if (key2 === lastHealth) return;
  lastHealth = key2;
  $("systemHealth").dataset.state = health.state;
  message("overallHealth", { ok: "RECEIVER OK", bad: "ACTION REQUIRED", warn: "CHECK DISK HEADROOM", unknown: "HEALTH NOT FULLY CONFIRMED" }[health.state]);
  $("healthItems").replaceChildren(...health.items.map((item) => {
    const node = document.createElement("div");
    node.className = "health-item";
    node.dataset.state = item.state;
    const label = document.createElement("strong"), detail = document.createElement("span");
    label.textContent = `${item.label}: ${item.state === "bad" ? "FAULT" : item.state === "warn" ? "WARNING" : item.state === "unknown" ? "UNKNOWN" : "OK"}`;
    detail.textContent = item.detail;
    node.append(label, detail);
    return node;
  }));
}
var maximized;
function restoreCard() {
  if (!maximized) return;
  const { card, button, scroll, title } = maximized;
  card.classList.remove("maximized");
  button.textContent = "Maximize";
  button.setAttribute("aria-label", `Maximize ${title}`);
  button.setAttribute("aria-expanded", "false");
  document.body.classList.remove("has-maximized");
  for (const [id, p] of plots) if (card.contains($(id))) p.setHeight(plotHeight(id));
  maximized = void 0;
  window.scrollTo(0, scroll);
  button.focus({ preventScroll: true });
}
for (const card of document.querySelectorAll("section.card")) {
  const top = document.createElement("div");
  top.className = "card-top";
  const heading = card.querySelector(":scope > .heading,:scope > h2"), title = card.querySelector("h2")?.textContent || "panel";
  if (heading) top.append(heading);
  const actions = document.createElement("div");
  actions.className = "card-actions";
  if (card.querySelector(".plot,.raw-grid")) {
    const controls = new PlotControlGroup();
    cardControls.set(card, controls);
    actions.append(controls.element);
  }
  const button = document.createElement("button");
  button.type = "button";
  button.className = "maximize";
  button.textContent = "Maximize";
  button.setAttribute("aria-expanded", "false");
  button.setAttribute("aria-label", `Maximize ${title}`);
  button.onclick = () => {
    if (maximized?.card === card) {
      restoreCard();
      return;
    }
    restoreCard();
    maximized = { card, button, scroll: window.scrollY, title };
    card.classList.add("maximized");
    document.body.classList.add("has-maximized");
    button.textContent = "Restore";
    button.setAttribute("aria-label", `Restore ${title}`);
    button.setAttribute("aria-expanded", "true");
    for (const [id, p] of plots) if (card.contains($(id))) p.setHeight(id.startsWith("raw-") ? Math.max(plotHeight(id), Math.floor((innerHeight - 200) / 4)) : Math.max(plotHeight(id), Math.min(650, innerHeight - 220)));
    card.scrollTop = 0;
    button.focus({ preventScroll: true });
  };
  actions.append(button);
  top.append(actions);
  card.prepend(top);
}
document.addEventListener("keydown", (event) => {
  if (event.key === "Escape") restoreCard();
});
$("day").onchange = () => {
  chosenDay = $("day").value;
  followLive = chosenDay === $("day").options[$("day").options.length - 1]?.value;
  void refreshRTI();
};
function clock() {
  message("utc", utc(Date.now() / 1e3));
  freshness();
  renderHealth();
}
clock();
setInterval(clock, 1e3);
var refreshing = false;
async function refresh() {
  if (refreshing) return;
  refreshing = true;
  $("refresh").disabled = true;
  try {
    await Promise.allSettled([refreshRTI(), refreshNoise(), refreshTelemetry(), refreshOperations(), refreshBackup(), refreshHistory(), refreshDetectionDiagnostics(), refreshDetectionOverview(), refreshMeteorPositions()]);
  } finally {
    refreshing = false;
    $("refresh").disabled = false;
    if (!document.body.dataset.initialReadyMs) document.body.dataset.initialReadyMs = String(Math.round(performance.now()));
  }
}
$("refresh").onclick = () => void refresh();
var detectionIndex;
var detectionPacket;
var detectionSelected = "";
var followLatestEcho = true;
var decisions = ["Unresolved", "Stationary-compatible", "Phase-inconsistent", "Radial head candidate", "Angular head candidate"];
async function refreshDetectionDiagnostics() {
  try {
    detectionIndex = await json("detection/index.json");
    const frames = newestFirst(detectionIndex.frames || []);
    if (!frames.length) throw Error("No completed diagnostic samples have arrived");
    if (followLatestEcho || !frames.some((f) => f.file === detectionSelected)) detectionSelected = frames[0].file;
    $("detectionFrame").replaceChildren(...frames.map((f) => {
      const o = document.createElement("option");
      o.value = f.file;
      o.textContent = utc(f.epoch_unix_s) + (f.recovered_event ? " \xB7 supplemental example" : "");
      o.selected = f.file === detectionSelected;
      return o;
    }));
    if (isEchoView()) await loadDetectionFrame();
  } catch (error) {
    message("detectionStatus", `Detection diagnostics delayed: ${error.message}`);
  }
}
async function loadDetectionFrame() {
  if (!/^frame-[0-9]+\.json$/.test(detectionSelected)) throw Error("Invalid diagnostic frame");
  const previous = detectionPacket?.epoch_unix_s;
  const file = detectionSelected;
  const packet = await json("detection/" + file);
  if (file !== detectionSelected || !isEchoView()) return;
  detectionPacket = packet;
  showDownload(file);
  if (detectionPacket.epoch_unix_s !== previous) {
    const head = detectionPacket.proposals.find((p) => p.published_match === true && p.decision === 3);
    if (head?.points.length) {
      const counts = [0, 0, 0, 0, 0];
      for (const p of head.points) counts[p[2]]++;
      $("detectionBeam").value = String(counts.indexOf(Math.max(...counts)));
    }
  }
  await drawDetectionFrame();
}
async function drawDetectionFrame() {
  const d = detectionPacket;
  if (!d || !isEchoView()) return;
  const beam = Number($("detectionBeam").value), b = d.beams.find((b2) => b2.beam === beam), nx = d.x.length - 1, nr = d.y.length - 1;
  const xlabel = `Seconds from ${utc(d.epoch_unix_s).slice(11, 19)} UTC`;
  const shown = d.proposals.filter((p) => p.points.some((p2) => p2[2] === beam));
  const layer = $("detectionLayer").value;
  const series = [];
  function overlay(name, color, radius, tracks) {
    const points = tracks.flatMap((track) => track.filter((p) => p[2] === beam).map((p) => [p[0], p[1]]));
    if (points.length) series.push({ name, color, line: false, radius, points });
  }
  if (layer === "all") overlay("Other supplemental proposals", "#87339e", 2, shown.filter((p) => p.decision < 3).map((p) => p.points));
  if (layer !== "saved") overlay("Supplemental head candidates", "#d45100", 3, shown.filter((p) => p.decision >= 3).map((p) => p.points));
  overlay("Saved detections", "#006bd6", layer === "saved" ? 2.3 : 1.5, d.published_tracks || []);
  const values = new Array(nx * nr).fill(null);
  if (b.pixels_hex && b.pixels_hex.length !== nx * nr * 4) throw Error("Invalid echo image dimensions");
  b.coverage.forEach((count, col) => {
    if (!count) return;
    for (let row = 0; row < nr; row++) {
      const i = row * nx + col;
      values[i] = b.pixels_hex ? parseInt(b.pixels_hex.slice(i * 4, i * 4 + 2), 16) * b.pixel_unit_db : d.display_floor_db;
    }
  });
  if (!b.pixels_hex) for (const [col, row, value] of b.cells) values[row * nx + col] = value;
  await draw("detectionOriginal", {
    bounds: [d.x[0], Math.max(60, d.y[0]), d.x.at(-1), Math.min(140, d.y.at(-1))],
    xlabel,
    ylabel: "Slant range (km)",
    series,
    field: { x: d.x, y: d.y, values, limits: d.background_limits_db, palette: "gray_r", missing_color: "#e1e9ef", label: "Power above background (dB)" }
  });
  const saved = (d.published_tracks || []).filter((track) => track.some((p) => p[2] === beam)).length;
  const age2 = Date.now() / 1e3 - d.epoch_unix_s;
  const enabled = detectionIndex.health?.supplement_enabled;
  const mode = typeof enabled === "boolean" ? `The live feed reports the supplement ${enabled ? "enabled" : "disabled"}.` : "Production detector status unavailable.";
  message("detectionMode", age2 > 900 ? "Production detector status is delayed." : mode);
  const state = !b.coverage.some(Boolean) ? "No sampled pulses in this beam" : saved ? `${saved} saved detection trace${saved === 1 ? "" : "s"} in this beam` : "No saved detection in this beam";
  message("detectionStatus", `${utc(d.epoch_unix_s)} \xB7 ${state}${followLatestEcho && age2 > 900 ? " \xB7 Latest sample delayed" : ""}`);
  const status = (match, complete) => match === true ? "Saved" : match === false ? complete ? "No match" : "Pending" : "Not checked";
  table($("detectionDecisions"), ["Proposal", "Selector decision", "Pulses", "Peak SNR (dB)", "Radial velocity (km/s)", "Moving / stationary range error (km)", "Phase prediction", "Detection match", "Voltage cut", "Saved fit overlap"], shown.map((p) => [String(p.id), decisions[p.decision], String(p.points.length), p.peak_excess_db?.toFixed(1) ?? "\u2014", p.radial_km_s?.toFixed(1) ?? "\u2014", `${p.range_error_km?.toFixed(3) ?? "\u2014"} / ${p.stationary_range_error_km?.toFixed(3) ?? "\u2014"}`, p.phase_prediction?.toFixed(3) ?? "\u2014", status(p.published_match, d.grouping_completed), status(p.cut_match, d.cutting_completed), p.fit_match === false && d.fitting_completed && p.passes_fit_peak_gate === false ? "Below 13.01 dB precheck" : status(p.fit_match, d.fitting_completed)]));
}
$("detectionFrame").onchange = () => {
  detectionSelected = $("detectionFrame").value;
  followLatestEcho = detectionSelected === newestFirst(detectionIndex.frames)[0]?.file;
  void loadDetectionFrame().catch((e) => message("detectionStatus", e.message));
};
for (const id of ["detectionBeam", "detectionLayer"]) {
  $(id).onchange = () => void drawDetectionFrame().catch((e) => message("detectionStatus", e.message));
}
var isEchoView = () => $("detectionView").value === "echo";
function attachSavedCells(plot) {
  const drawBase = plot.draw.bind(plot);
  plot.draw = () => {
    drawBase();
    paintSavedCells(plot);
  };
  plot.canvas.addEventListener("pointermove", (event) => {
    const rect = plot.canvas.getBoundingClientRect();
    const x = (event.clientX - rect.left) * plot.canvas.width / rect.width;
    const y = (event.clientY - rect.top) * plot.canvas.height / rect.height;
    const hits = plot.groupHits.filter(([l, t, w, h]) => x >= l && x < l + w && y >= t && y < t + h);
    plot.canvas.title = hits.map((hit) => hit[4].map(([id, v]) => "Group #" + id + " \xB7 " + v.toFixed(1) + " dB").join(" / ")).join(" \xB7 ");
  });
  paintSavedCells(plot);
}
function paintSavedCells(plot) {
  plot.groupHits = [];
  plot.canvas.title = "";
  const { savedCells, field } = plot.spec;
  if (!savedCells?.length) return;
  const [x0, y0, x1, y1] = plot.viewport.bounds();
  const [left, top, width, height] = plot.rect;
  const { x, y } = field, ctx = plot.canvas.getContext("2d");
  const ratio = Math.min(devicePixelRatio || 1, 2);
  const px = (i) => Math.round(ratio * (left + width * ((x[i] - x[0]) / (x.at(-1) - x[0]) - x0) / (x1 - x0)));
  const py = (i) => Math.round(ratio * (top + height * (y1 - (y[i] - y[0]) / (y.at(-1) - y[0])) / (y1 - y0)));
  ctx.save();
  ctx.resetTransform();
  ctx.beginPath();
  ctx.rect(left * ratio, top * ratio, width * ratio, height * ratio);
  ctx.clip();
  const { focus, isolated, byGroup } = plot.spec;
  for (const [c, r, members] of savedCells) {
    const active2 = focus && members.find(([id]) => id === focus);
    if (isolated && !active2) continue;
    const l = px(c), t = py(r + 1);
    const db = isolated ? active2[1] : Math.max(...members.map(([, v]) => v));
    ctx.fillStyle = byGroup ? members.length > 1 ? overlapColor : groupColor(members[0][0]) : detectionColor(db);
    const w = Math.max(1, px(c + 1) - l), h = Math.max(1, py(r) - t);
    ctx.fillRect(l, t, w, h);
    plot.groupHits.push([l, t, w, h, members]);
  }
  ctx.restore();
}
var modeCaption = $("detectionCaption").textContent;
var key = $("detectionKey");
var picker = $("meteorGroup");
var isolate = $("isolateGroup");
function updateGroupKey(groups, focus, byGroup) {
  key.replaceChildren();
  function swatch(color, label) {
    const item = document.createElement("span"), chip = document.createElement("i");
    item.style.whiteSpace = "nowrap";
    chip.style.cssText = "display:inline-block;width:1em;height:.8em;margin:0 .3em 0 .8em;background:" + color;
    item.append(chip, label);
    key.append(item);
  }
  if (byGroup) {
    key.append("Saved groups");
    for (const { id } of groups.slice(0, 24)) swatch(groupColor(id), "#" + id);
    if (groups.length > 24) key.append(" \xB7 " + (groups.length - 24) + " more");
    swatch(overlapColor, "Shared cell");
  } else {
    key.append("Peak SNR (dB)");
    for (const [db] of detectionScale) swatch(detectionColor(db), String(db) + (db === 40 ? "+" : ""));
  }
  if (focus) key.append(" \xB7 Inspecting #" + focus + " \xB7 updates paused");
}
function focusGroup() {
  const plot = plots.get("detectionOriginal");
  if (!plot?.spec.savedCells) return;
  const bounds = groupBounds(plot.spec.field, plot.spec.savedCells, Number(picker.value));
  plot.viewport.reset();
  if (bounds) plot.viewport.zoom_box(...bounds);
  void drawDetectionOverview();
  if (!bounds) void refreshDetectionOverview();
}
picker.onchange = focusGroup;
for (const [button, step] of [["prevGroup", -1], ["nextGroup", 1]]) {
  $(button).onclick = () => {
    const n = picker.options.length - 1;
    if (!n) return;
    picker.selectedIndex = picker.selectedIndex === 0 ? step === 1 ? 1 : n : 1 + (picker.selectedIndex - 1 + step + n) % n;
    focusGroup();
  };
}
isolate.onchange = $("meteorColor").onchange = () => void drawDetectionOverview();
var modePacket;
function showDownload(file) {
  $("mfDownload").href = "detection/" + file;
  $("mfDownload").hidden = false;
}
async function refreshDetectionOverview() {
  if (isEchoView() || picker.value) return;
  const view = $("detectionView").value, file = view === "live" ? "overview.json" : "mesomode.json";
  try {
    const packet = await json("detection/" + file);
    if (view !== $("detectionView").value || picker.value) return;
    modePacket = packet;
    await drawDetectionOverview();
    if (view === $("detectionView").value) showDownload(file);
  } catch (error) {
    if (view === $("detectionView").value) message("detectionOverviewStatus", "Matched-filter view delayed \xB7 " + error.message);
  }
}
async function drawDetectionOverview() {
  const d = modePacket;
  if (!d || isEchoView()) return;
  const selected = $("detectionOverviewBeam").value;
  const { values, cells, groups } = detectionField(d, selected);
  const count = groups.length, byGroup = $("meteorColor").value === "group";
  const focus = Number(picker.value);
  if (byGroup) cells.sort((a, b) => a[2].length - b[2].length);
  else cells.sort((a, b) => Math.max(...a[2].map((m) => m[1])) - Math.max(...b[2].map((m) => m[1])));
  picker.replaceChildren(new Option("All groups", ""), ...groups.map(({ id, size }) => new Option("#" + id + " \xB7 " + size + " cells", String(id))));
  picker.value = focus ? String(focus) : "";
  $("prevGroup").disabled = $("nextGroup").disabled = !count;
  isolate.disabled = !focus;
  if (!focus) isolate.checked = false;
  updateGroupKey(groups, focus, byGroup);
  await draw("detectionOriginal", {
    bounds: [d.x[0], d.y[0], d.x.at(-1), d.y.at(-1)],
    xlabel: "Time (UTC)",
    ylabel: "Slant range (km)",
    utc_origin_seconds: d.epoch_unix_s,
    series: [],
    savedCells: cells,
    focus,
    isolated: isolate.checked,
    byGroup,
    field: { x: d.x, y: d.y, values, limits: [d.display_floor_db, 20], palette: "gray_r", missing_color: "#e1e9ef", label: "Search peak above background (dB)" }
  });
  const seconds = d.end_unix_s - d.epoch_unix_s;
  const delay = " \xB7 " + age(new Date(d.end_unix_s * 1e3).toISOString()) + " old" + (d.represented_pulses ? " \xB7 " + d.represented_pulses.toLocaleString() + " pulses" : "");
  $("detectionOverviewStatus").classList.toggle("stale", Date.now() / 1e3 - d.end_unix_s > 900);
  message("detectionOverviewStatus", `${utc(d.epoch_unix_s)} to ${utc(d.end_unix_s).slice(11)} \xB7 ${seconds.toFixed(1)} s \xB7 ${count} saved detections in view${delay}`);
}
$("detectionOverviewBeam").onchange = () => {
  const d = modePacket;
  if (picker.value && d && !detectionField(d, $("detectionOverviewBeam").value).groups.some((g) => g.id === Number(picker.value))) {
    picker.value = "";
    plots.get("detectionOriginal")?.viewport.reset();
  }
  void drawDetectionOverview().catch((e) => message("detectionOverviewStatus", e.message));
};
$("detectionView").onchange = () => {
  const echo = isEchoView();
  picker.value = "";
  modePacket = null;
  $("mfDownload").hidden = true;
  for (const id2 of ["detectionEchoControls", "detectionStatus", "detectionReview"]) $(id2).hidden = !echo;
  for (const id2 of ["detectionOverviewControls", "detectionOverviewStatus"]) $(id2).hidden = echo;
  key.hidden = echo;
  message("detectionCaption", echo ? "Darker echoes are stronger. Blue-gray bands mark times with no sampled pulse in this beam." : modeCaption);
  const id = echo ? "detectionStatus" : "detectionOverviewStatus";
  plots.get("detectionOriginal")?.reset();
  message(id, "Loading\u2026");
  const target = echo ? detectionSelected ? loadDetectionFrame() : refreshDetectionDiagnostics() : refreshDetectionOverview();
  void target.catch((e) => message(id, e.message));
};
async function refreshMeteorPositions() {
  try {
    const d = await json("detection/positions.json");
    const extent = d.points.reduce((limit, [x, y]) => Math.max(limit, Math.abs(x) * 1.05, Math.abs(y) * 1.05), 46);
    const series = ["-10", "-3"].map((gain, i) => ({
      name: gain + " dB beam gain",
      color: i ? "#7b2f14" : "#b46a06",
      line: true,
      radius: 0,
      line_width: i ? 2 : 1.6,
      points: beamContours[gain].flatMap((line) => [[null, null], ...line])
    }));
    series.unshift({ name: "Fitted meteors", color: "#1264a7", line: false, radius: 1.35, points: d.points });
    await draw("meteorPositions", {
      bounds: [-extent, -extent, extent, extent],
      equal_aspect: true,
      xlabel: "East\u2013west position (km)",
      ylabel: "North\u2013south position (km)",
      series
    });
    const delay = Date.now() / 1e3 - d.end_unix_s > 1800 ? " \xB7 Position feed delayed" : "";
    message("meteorPositionsStatus", `${utc(d.start_unix_s)} to ${utc(d.end_unix_s)} \xB7 ${d.points.length} saved fits${delay}`);
  } catch (error) {
    message("meteorPositionsStatus", `Meteor positions unavailable: ${error.message}`);
  }
}
$("latestMF").onclick = () => {
  $("detectionView").value = "live";
  $("detectionView").onchange();
};
$("latestEcho").onclick = () => {
  followLatestEcho = true;
  detectionSelected = "";
  $("detectionView").value = "echo";
  $("detectionView").onchange();
};
void refresh();
setInterval(() => void refresh(), 3e5);
setInterval(() => {
  if (!document.hidden && !refreshing) void refreshBackup();
}, 6e4);
