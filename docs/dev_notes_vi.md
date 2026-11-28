# EIT_IdxUQ — Ý tưởng 5: bất định và độ phân giải ở mức chỉ số lâm sàng

Tác giả: Hoang Nhut Huynh · MATLAB R2019b+ (chỉ lõi, không toolbox, không parfor) · EIDORS v3.12-ng

Gói này là một lớp đặt lên trên bất kỳ bộ tái tạo tuyến tính nào của EIDORS. Ma trận tái tạo được đọc thẳng từ `inv_solve` bằng cách đưa vào các vectơ đơn vị, nên baseline đúng là mã của EIDORS. Baseline mặc định: GN với prior Laplace, NOSER và Tikhonov. GREIT không có, vì `mk_GREIT_model` của EIDORS 3.12 chỉ làm được với mô hình 3D. Từ đó gói tính GI, CoV, RL, ΔEELI và đường OD/CL kiểu Costa, kèm độ lệch chuẩn dự đoán (Monte Carlo nhiễu loạn và phương pháp delta), thiên lệch do phân giải hoặc sai lệch mô hình, hệ số hiệu chỉnh độ phủ κ, bản đồ PSF và phép hài hoà phân giải giữa các thiết bị.

**Trạng thái (2026-11-21):** E1 đã chốt ở lần chạy `shift_ens100`, với khoảng chính là `*_shift` và chỉ số chính `mean_cov_prior_shift`. E2 có thêm ensemble sai lệch mô hình cùng phần kiểm trên prior. E3–E5 chờ dữ liệu thật (xem mục Dữ liệu thật).

## Cấu trúc

```
setup_idxuq.m          thêm path, khởi động EIDORS
run_all_sim.m          E1, E2, E6 (mô phỏng)
run_real.m             E3, E4, E5 (dữ liệu EIDORS thật)
config/default_config  MỌI tham số chỉnh được (đều được ghi vào nhật ký)
config/smoke_config    cỡ rất nhỏ để thử code chạy được
core/                  toán tử, chỉ số, UQ, Costa, PSF, hài hoà, đọc dữ liệu
sim/                   giải phẫu giải tích, chuỗi thời gian, ground truth, nhiễu
logging/               run_experiment + nhật ký chạy
experiments/           E1–E6
data/data_registry.m   đường dẫn và metadata dữ liệu thật (tên tệp đã lấy từ trang EIDORS)
runs/                  được tạo khi chạy: mỗi lần chạy một thư mục + RUN_LOG.md
```

## Bắt đầu

Thư mục làm việc: `D:\Nhut\EIT_IdxUQ` (để EIDORS ở `D:\Nhut\EIT_IdxUQ\eidors-v3.12-ng`, dữ liệu thật ở `D:\Nhut\EIT_IdxUQ\EIDORS_data`). Mọi đường dẫn trong code (EIDORS, `runs`, dữ liệu) đều tính tương đối theo thư mục chứa `setup_idxuq.m`, nên chuyển cả thư mục đi đâu cũng chạy được mà không phải sửa code.

```matlab
setup_idxuq();   % tự tìm EIDORS trong <thư mục code>\eidors-v3.12-ng
mk_library_model('list')                % kiểm tên mô hình trong default_config
cfg = smoke_config(default_config());
run_experiment(@E1_sim_coverage, cfg);  % vài phút; chỉ để kiểm code
```

Sau đó đặt `smoke = false` trong `run_all_sim.m`.

## Dữ liệu thật

Tải 4 tệp zip, giải nén mỗi bộ vào một thư mục con của `EIDORS_data`. Tệp trong zip nằm ở thư mục con nào cũng được, vì `data_registry` tìm đệ quy.

| Thư mục trong `EIDORS_data` | Tệp zip |
|---|---|
| `gh_pleural_cavity` | https://eidors3d.sourceforge.net/data_contrib/gh_pleural_cavity/gh_data_2006.zip |
| `Dargaville-ICM2010` | https://eidors3d.sourceforge.net/data_contrib/Dargaville-ICM2010/Dargaville-ICM2010-data-g08.zip và `...-g10.zip` |
| `if-peep-acute-lung-injury` | https://eidors3d.sourceforge.net/data_contrib/if-peep-acute-lung-injury/if_data_2003.zip |

Sau đó chạy `run_real`. Thứ tự đọc kết quả:

1. E3: đọc `tv_pos_frac` (phải gần 1, nếu không thì đổi `sign`) và tâm TV `(u, v)` (phải gần (0.5, 0.5–0.6), nếu không thì kiểm `ventral_is_ymax` / `right_is_xmin`).
2. E4: đáp ứng liều khí và dịch màng phổi.
3. E5: chạy lần đầu ở chế độ INSPECT. Đọc ranh giới bậc PEEP trong `E5_eeli_fileNN.csv`, điền vào `segments`, rồi chạy lại.

4. E9: khoảng sai lệch mô hình cho EELI_rel (E7 không dịch chỉ số này). Hệ số hiệu chỉnh F = g_T/g_N lấy từ ensemble trên lưới heo, khớp theo biên độ dữ liệu ||ΔV||/||V_ref||. `extrap` = biên độ thật vượt dải mô phỏng (đã kẹp). `frac_draws_same_rho` = tỉ lệ lần rút giữ nguyên thứ tự (Spearman) sau hiệu chỉnh.
5. Hình cho bài: `make_figures()` (thư mục `figures/`) vẽ Fig. 1–8 từ các CSV/MAT đã lưu (thư mục run khai trong `figures/fig_runs.m`), xuất `figures/out/*.pdf/.svg/.png` (600 dpi) đúng khổ IEEE. Riêng `fig_real_images()` (Fig. 5, ảnh) tái tạo lại bản ghi thật một lần. Tổng mỗi ảnh ΔEELI được in ra để đối chiếu với E4 `yG@300` và E5 `EELIrel` ở PEEP 25.

Điện cực của lưới 2D được đánh số lại (`idx_order_electrodes`) sao cho số 1 nằm ở xương ức và số tăng dần về phía bên phải bệnh nhân, đúng như mô tả trên các trang dữ liệu Goe-MF II.

## Nhật ký chạy (thử và sai)

Mỗi lần gọi `run_experiment(@E?, cfg)` sẽ:

1. tạo `runs/<thí nghiệm>/<yyyymmdd_HHMMSS>_<tag>/` gồm `config.mat`, `config.txt`, `console.txt`, `metrics.mat`, `E?_results.mat` và các file CSV kết quả;
2. ghi thêm một mục vào `runs/RUN_LOG.md`: giả thuyết, **các tham số đã đổi so với lần chạy trước của cùng thí nghiệm (tự so sánh)**, các chỉ số chính, đường dẫn thư mục, và một dòng `Conclusion:` để bạn tự điền kết luận;
3. ghi thêm một dòng vào `runs/run_index.csv`, và **mọi metric dạng số vào `runs/metrics_long.csv`** (run_id, experiment, tag, status, metric, value): một file cho mọi lần chạy, lọc hoặc pivot thẳng trong Excel/pandas;
4. nếu chạy lỗi, vẫn ghi nhật ký với trạng thái FAILED kèm thông báo lỗi.

**Mặc định không vẽ và không lưu hình** (`cfg.run.save_figs = false`). Phần trước đây phải nhìn hình thì nay có số thay thế:

| Trước (hình) | Nay (số / CSV) |
|---|---|
| Bản đồ PSF (E1, E6) | `psf_pe_mean_p95`, `psf_radius_mean_p95` trong metrics |
| Đường CL/OD (E2) | `E2_summary.csv` (true, res, mean, SD, độ phủ cho từng điểm PEEP) |
| Hình inspect (E3, E4) | `*_breaths.csv` + metrics `check`: số nhịp, chu kỳ, `tv_pos_frac` (gần 1 là dấu đúng; gần 0 thì đổi `sign`), tâm TV `(u, v)` (lệch xa 0.5 thì kiểm lại cờ hướng ảnh) |
| Vết EELI để đọc ranh giới bậc PEEP (E5) | `E5_eeli_fileNN.csv` |

Khi kết quả đã chốt và cần hình cho bài báo: đặt `cfg.run.save_figs = true` (chỉ lưu PNG 120 dpi, không lưu `.fig`).

Vòng lặp khuyến nghị:

```matlab
cfg = default_config();
cfg.run.tag = 'lam0p1';
cfg.run.hypothesis = 'lambda lớn hơn làm CoV bias tăng nhưng SD giảm';
cfg.recon.methods = {'GN_laplace@0.01','GN_laplace@0.03','GN_laplace@0.1'};
run_experiment(@E1_sim_coverage, cfg);
runlog_compare('E1_sim_coverage')       % bảng so sánh tất cả các lần chạy
```

Các "núm" nên thử trước: `recon.methods` (λ, prior Laplace/NOSER/Tikhonov), `index.roi_frac`, `uq.noise_cov` / `uq.shrink`, `uq.n_mc`, `breath.*`, `harm.sigma` / `harm.beta`, `sim.noise_hetero`, `sim.vt_jitter`. Tài liệu đã nói rõ ý tưởng ban đầu chưa chắc tốt nhất, nên mỗi lần chỉ đổi một nhóm tham số để phần tự so sánh trong RUN_LOG đọc được.

## Thí nghiệm ↔ tuyên bố (ma trận claim–evidence)

Detected axes: task_type=signal-processing (bài toán ngược + ước lượng), evidence_type=statistical/robustness/baseline/real-world, failure_mode=overclaimed-results/no-condition-test, stage=planning.

| Tuyên bố | Bằng chứng cần | Có trong gói | Còn thiếu | Rủi ro phản biện |
|---|---|---|---|---|
| C1 SD dự đoán khớp SD thực nghiệm | Mô phỏng nhiều lần nhiễu; thật: SD giữa các nhịp so với SD dự đoán | E1 `sd_ratio`; E3 `ratio` | — | Major nếu thiếu E3 |
| C2 Khoảng 95% phủ đúng chỉ số đã phân giải | Độ phủ theo kịch bản | E1 `cov_res` | — | Major |
| C3 Thiên lệch do phân giải hoặc sai lệch mô hình tách khỏi nhiễu | g_res − g_true, bản đồ PSF | E1 `bias_res`, `E1_resolution_maps` | Γε từ Ý tưởng 3 chưa nối vào | Major |
| C4 Một hệ số κ hiệu chỉnh xong vẫn đúng trên họ kịch bản giữ lại | Hiệu chỉnh trên họ nhẹ, kiểm trên họ nặng hơn hoặc có xoay | E1 `kappa`, `cov_test_cal` | Họ hình dạng thật thứ hai (thùng phantom) | Critical (reviewer chắc chắn hỏi) |
| C4' Độ nhạy chỉ số theo λ và phương pháp | Quét λ, ba phương pháp | E1 với nhiều spec | **GN-TV và GREIT chưa có** (GREIT của EIDORS chỉ hỗ trợ 3D) | **Critical**: tài liệu ghi GN-TV là baseline bắt buộc |
| C5 OD/CL và PEEP giao cắt có khoảng tin cậy | Mô phỏng PEEP giảm dần; thật: cg-2012-ARDS | E2 (mô phỏng) | Bản dùng dữ liệu thật cg-2012 + bảng áp lực | Major |
| C6 Đáp ứng liều có khoảng tin cậy trên dữ liệu thật | gh_pleural 0–300 ml: độ dốc, R², dấu, LR, thuận nghịch | E4 | Chỉ một con vật | Major (n = 1) |
| C7 EELI/CoV đơn điệu theo PEEP | Spearman theo từng nhánh + bootstrap | E5 | Bảng phân đoạn PEEP phải điền tay | Minor |
| C8 Hài hoà phân giải làm chỉ số khớp giữa thiết bị | Hai thiết bị mô phỏng; thật: Swisstom/Midas/Dräger | E6 (mô phỏng) | Ba bộ người khoẻ (Dräger là CC-ND) | Major |

Ưu tiên sửa (theo mức đóng khoảng trống bằng chứng):

1. **Thêm GN-TV** (`inv_solve_TV_pdipm` + `prior_TV`). Vì phi tuyến nên MC phải giải lại cho từng mẫu, rất tốn; nên làm trên ảnh TV trung bình chứ không trên từng frame.
2. **Kiểm κ trên họ sai lệch khác**: hiệu chỉnh trên biến dạng elip, kiểm trên một mô hình ngực khác (ví dụ `neonate_16el` co giãn) hoặc trên phantom biến dạng của Ý tưởng 3.
3. **E2 trên dữ liệu thật cg-2012-ards-recruitment** (bảng PEEP và áp lực đẩy có sẵn theo tệp).
4. E6 trên ba bộ người khoẻ, chỉ để kết quả chính không phụ thuộc vào bộ Dräger.

Lằn ranh khi viết bài: không có kết quả nào được tạo sẵn trong gói này. Mọi con số phải lấy từ `runs/`. Với n = 1 con vật, câu chữ chỉ nên ở mức "trên bản ghi này".

## Định nghĩa đang dùng ([M] = phải đối chiếu bài gốc)

- ROI chức năng: `tv ≥ roi_frac·max(tv)`.
- GI = Σ|TV−median|/ΣTV [M, Zhao 2009]. CoV = 100·Σv·TV/ΣTV, với 0 là bụng và 100 là lưng [M]. RL = phần TV ở nửa phải.
- ΔEELI_rel = (EELI_B − EELI_A)/TV_A, trong đó EELI là tổng ảnh cuối thở ra trên toàn lồng ngực.
- Costa: CL/OD tích luỹ từ độ giãn nở pixel = TV/ΔP [M, Costa 2009].
- Mô phỏng dùng xấp xỉ tuyến tính ΔZ ∝ −Δσ, nên chỉ có các chỉ số bất biến theo tỉ lệ (GI, CoV, RL, ΔEELI/TV, Costa %) là so được với ground truth.
- **Hiệu chỉnh thiên lệch bootstrap** (`U.point_bc = 2·ĝ − mean(mẫu MC)`): bỏ thiên lệch do nhiễu của các chỉ số phi tuyến (GI, và Costa vì lấy max theo PEEP). Các cột `*_bc` trong metrics và CSV.
- **Giá trị thật ở độ phân giải của phương pháp** (`sim_truth_blur`): ảnh TV thật làm mờ bằng Gaussian có cùng bán kính nửa cực đại với PSF trung bình của từng phương pháp. Tách thiên lệch tổng `g_res − g_true` thành `bias_resol = g_blur − g_true` (do độ phân giải, không tránh được) và `bias_model = g_res − g_blur` (do sai hình ngực, đai xoay, artefact). Các cột `g_blur`, `cov_blur*`.
- **Khoảng tin cậy có tính sai lệch mô hình** (E1, cột `*_mod`): `ĝ ± z·sqrt(SD_nhiễu² + SD_mô hình²)`. `SD_mô hình` là độ lệch RMS của chỉ số không nhiễu trên một tập lấy mẫu ngẫu nhiên góc xoay đai và độ sai hình theo phân bố tiên nghiệm (`cfg.e1.ens_*`), độc lập với lưới kịch bản dùng để kiểm. Thay cho hệ số κ.
- **Costa có khớp đường cong theo PEEP từng pixel** (`idx_costa(..., fit)`: `none`, `poly2`, `poly3`, `movmean3`) trước khi lấy cực đại, để giảm thiên lệch dương do lấy max trên dữ liệu nhiễu. E2 so mọi tổ hợp phương pháp × cách khớp trong cùng một lần chạy (`cfg.e2.costa_fits`).
- Phương pháp delta cho ΔEELI/TV đã có số hạng hiệp phương sai tử–mẫu (cùng dùng các frame cuối thở ra của đoạn A).
- **Khoảng dịch bias** (`*_shift`, E1 và E2): `(ĝ − b_mod) ± z·sqrt(SD_nhiễu² + sd_err²)`. Trong đó `b_mod` và `sd_err` là trung bình và độ lệch chuẩn của sai số (chỉ số không nhiễu − đích) trên ensemble. Khoảng này hẹp hơn `*_mod` khi sai số mô hình chủ yếu là bias cố định. `hw_*` là nửa độ rộng trung bình.
- **Khoảng báo cáo cho dEELI_rel:** dùng `*_mod`, không dùng `*_shift`. Sai số mô hình của dEELI gần như là một bias cố định (−0.03, sd_err chỉ 0.001–0.002), nên khoảng `shift` rất hẹp (nửa độ rộng khoảng 0.007) và hụt nhẹ (0.91–0.95 ở các lượt lam_real và greit2d). Nguyên nhân là ngay khoảng nhiễu cũng chỉ đạt khoảng 0.90 so với đích không nhiễu của nó, dù tỉ lệ SD MC/thực nghiệm xấp xỉ 1. Khoảng `mod` cho coverage 1.00 với nửa độ rộng 0.055–0.065. Khoảng "hybrid" (shift cho GI/CoV/RL, mod cho dEELI) đạt 0.95–0.99 trung bình theo phương pháp.
- **Độ phủ trung bình trên prior** (`E?_prior_coverage.csv`): kiểm trên các kịch bản mới lấy từ cùng phân bố tiên nghiệm sai lệch (seed khác với seed của ensemble). Đây là đại lượng mà khoảng `*_mod`/`*_shift` được hiệu chỉnh cho. Lưới cố định chỉ để chỉ ra chỗ nào khoảng hụt, vì các điểm sát biên prior không thể đạt 0.95 ở từng điểm.
- Khoảng tin cậy là độ phân tán tần suất của bộ ước lượng dưới nhiễu đo, không phải hậu nghiệm Bayes. Thiên lệch được báo cáo riêng (C3), và κ là bước hiệu chỉnh. Cách này tránh được phản biện "hậu nghiệm phụ thuộc prior" nêu trong mục (6) của tài liệu.

## Phải kiểm trước khi tin kết quả ([UNVERIFIED])

1. Lưới: `idx_make_fmdl` lấy đường biên `<hình>` trong `shape_library` (adult_male, pig_23kg, neonate…) rồi chia lưới 2D bằng `ng_mk_2d_model`. Tên `<hình>_<N>el` là lưới tái tạo (maxh 0.08). `<hình>_<N>el_lungs` là lưới sinh dữ liệu, mịn hơn (maxh 0.056), để hai lưới khác nhau và tránh inverse crime ở m = 0. Lưới được lưu tạm trong phiên MATLAB (`clear idx_make_fmdl` để chia lại).
2. Hướng ảnh: `ventral_is_ymax = false`, `right_is_xmin = true` (lấy theo nhãn trong tutorial `if_peep_trial` của EIDORS cho pig_23kg). Kiểm bằng tâm TV của E3/E4.
3. `stim_opts` của Goe-MF II (`rotate_meas` có cần không). Kiểm hình chữ U của điện áp hoặc sai số reciprocity.
4. Tệp gốc của g10 ở Dargaville: trang ghi cả `g10-c003` lẫn `g10-c005`. Registry dùng tệp nào có trong zip.

## Chưa làm (cố ý, để gọn)

FRIC (chưa chắc định nghĩa), UQ dạng hậu nghiệm Bayes, Γε của Ý tưởng 3 (chỉ cần cộng vào `Gn` trước khi gọi `idx_uncertainty`), tương quan thời gian giữa các frame trong phương pháp delta (MC trên toàn chuỗi đã bao phần phát hiện nhịp; bootstrap theo khối bao phần sinh lý).

## Revision 2026-11-23 (review strict SNA-A)

Bản trước và findings ban đầu: `paper/archive/` (`manuscript_v2_2026-11-22.tex`, `references_v2…`, `highlights_v2…`, `review_strict_snaa_2026-11-23.md`, `code_v2/`). Nhật ký sửa: `paper/revision_2026-11-23.md`.

Chạy thêm (chỉ code, chưa chạy): `run_revision.m`, đặt `smoke = true` trước để kiểm code.

| Lệnh | Finding | Đầu ra |
|---|---|---|
| `A1_cluster_ci` | M1: CI cluster bootstrap theo hình học cho coverage E1 (và E2 nếu chạy lại) | `A1_E1_cluster_ci.csv`, `A1_E2_cluster_ci.csv` |
| `E11_real_contour` | M7, C1: b_mod / s_err của ensemble heo với contour pig_23kg, neonate, adult_male; tâm prior m0 = 0, ±0.15; mẫu thông khí cố định / ngẫu nhiên; tỉ lệ plateau bị loại trừ tính lại từ `E7_real_intervals.csv` | `E11_contour.csv`, `E11_real_excl.csv` |
| `E10_sim_pattern` | C1, M3, M1: mẫu thông khí ngẫu nhiên (`idx_draw_pattern`, `cfg.e10.pattern`) trong ensemble và test; khoảng noise / modF / shiftF / modP / shiftP / cal; coverage của khoảng within-subject; CI cluster | `E10_ensemble.csv`, `E10_prior_coverage.csv`, `E10_diff_coverage.csv` |
| `E2_sim_costa` (tuỳ chọn, `rerun_e2 = true`) | M1 cho CL/OD/Pcross: E2 giờ lưu `Hn/Hm/Hs` theo từng ca | `E2_results.mat` |

Hình (M10): `figstyle` đổi sang khổ Elsevier 190 / 90 mm, chữ 7.5 / 8.5 pt; `fig1_framework` vẽ lại (ký hiệu s_n, s_err, s_rms, k̄; dòng có công thức dùng LaTeX); `fig_real_images` khổ 190 mm, nhãn colorbar dùng ký tự Δ Unicode. Cần chạy lại `make_figures` và `fig_real_images`, rồi kiểm cỡ chữ và chồng chữ.
