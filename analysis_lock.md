# Khóa phân tích VILRR

Khóa ngày 2026-09-25. Sau file này, dừng thí nghiệm và chuyển sang viết bài. Mọi số trong bản thảo phải truy được về một JSON trong `Result/`.

## 1. Checklist

| Mục | Trạng thái | Bằng chứng |
| --- | --- | --- |
| Bootstrap theo bệnh nhân cho đảo dấu chính | Xong | `vr9_closing.json`, 2,000 lần lấy lại bệnh nhân, 207–209 bệnh nhân test |
| CI cho Δ_M0, Δ_M2, Δ_M0 − Δ_M2 | Xong | `vr9_closing.json`, cả bốn họ learner |
| Độ nhạy với định nghĩa concept | Xong | 7 định nghĩa: tertile, quartile, quintile, median, slope, within_slope, rank_slope |
| Kiểm chứng ký hiệu T4/T5 | Xong, đạt | `vr10_symbolic.json`, `all_passed = true` |
| Unit test các trường hợp biên | Xong, 25/25 đạt | `Code/test_reversal_theory.py` |
| Khóa ký hiệu | Xong | Mục 2 |
| Khóa outcome chính và phụ | Xong | Mục 3 |
| Đánh dấu phân tích thăm dò | Xong | Mục 3 |
| Loại metric E0 → E1 → E2 | Xong | Mục 4 |
| Không dùng proxy size từ tile ảnh | Xong | Mục 4 |
| Không claim representation reversal tổng quát | Xong | Mục 5 |
| Không claim ICDL vượt trội trên mọi cohort | Xong | Mục 5 |

## 2. Ký hiệu (dùng thống nhất trong bài và trong code)

| Ký hiệu | Nghĩa | Tên trong code |
| --- | --- | --- |
| D | bệnh thật (ẩn ngoài tập đã xác minh) | `D` |
| F | được gắn cờ "lesion of interest" | `F` |
| S | có mô bệnh học (xác minh), S ⊂ F | `S` |
| Y = D·S | nhãn ác tính ghi nhận | `Y` |
| t ∈ {0, 1} | tertile dưới và trên của concept, cắt trên toàn cohort | `SV.tertile` |
| π_t¹, π_t⁰ | P(S=1 \| D=1, t), P(S=1 \| D=0, t) | `pi1`, `pi0` |
| A = π_1¹/π_0¹, B = π_1⁰/π_0⁰ | tỉ số xác minh ác tính và lành | `logA`, `logB` |
| θ = log OR_D | tương phản bệnh thật | `theta` |
| δ = log B − log A | tương phản chọn lọc vi phân | `delta` |
| q(x), σ(x) | P(Y=1 \| x), P(S=1 \| x) | `q`, `sigma` |
| s(x), s_min | P(S=1 \| D=1, x) và sàn giả định | `s`, `s_min` |
| 𝓘_D(x; s) | khoảng định danh của P(D=1 \| x) | `disease_interval` |
| M0, M2 | learner trên Y toàn bộ; learner chỉ trên S=1 | `erm_y`, `erm_verified` |
| Δ_m,k | tương phản học được: logit TB tertile trên − dưới, trên cùng quần thể test | `vr9` |

Đánh số trong bài (khác với đánh số trong proposal):

| Trong bài | Trong proposal và code |
| --- | --- |
| Theorem 1 (điều kiện đảo dấu) | T4 |
| Theorem 2 (đảo dấu của learner) | T5 |
| Proposition 1 (cận tương phản bệnh) | T1 |
| Proposition 2 (khoảng của B) | T2 |
| Proposition 3 (khoảng định danh từng tổn thương) | T3 |

## 3. Outcome

**Chính (confirmatory).**
- P1. Đảo dấu của tương phản học được giữa M0 và M2 trên cùng quần thể test, định nghĩa tertile, ở hai họ head (tabular, ảnh đóng băng), với CI bootstrap theo bệnh nhân. Ba concept chính theo v3: color variegation, size, lesion-skin contrast.
- P2. Khớp giữa đảo dấu quan sát và Theorem 1–2: lưới phase diagram (648 điểm), learner MLP hữu hạn mẫu (24 điểm), và đồng nhất thức độ dốc trên ISIC-2024.
- P3. PAD-UFES là trường hợp biên: A = 1 chính xác, suy giảm mà không đảo dấu.

**Phụ (secondary).**
- S1. Cùng P1 cho fine-tune và linear probe (4 họ learner).
- S2. Asymmetry và border irregularity.
- S3. Sáu định nghĩa concept thay thế.
- S4. Proposition 1–3 trên ISIC-2024.

**Thăm dò (exploratory), phải được ghi nhãn như vậy trong bài.**
- E1. ICDL, dự đoán theo giả định, tipping point cá thể. *(Đã bỏ khỏi bản nộp, xem Mục 33.)*
- E2. ℋ có cấu trúc (theo tầng, dùng chung).
- E3. Chẩn đoán representation: probe, alignment, can thiệp layer 3, readout chung, CKA.

## 4. Loại bỏ

- Metric đổi dấu E0 → E1 → E2: không hợp lệ, vì nó trộn hành vi mô hình với chọn lọc quần thể đánh giá. Không dùng ở bất kỳ đâu.
- Proxy size đo từ tile ảnh: Spearman ≈ 0 với TBP. Size chỉ xuất hiện qua giá trị TBP.
- SVCL (L_stage, L_sep): không tạo khác biệt trong ablation. Không trình bày như một phương pháp.
- AUROC_D trên tập đã xác minh không được dùng để xếp hạng phương pháp, vì chính nó bị Berkson.

## 5. Claim được phép và không được phép

| Được phép | Không được phép |
| --- | --- |
| "can reverse", trong điều kiện δ vượt θ | đảo dấu là phổ quát |
| decision/learning reversal | representation reversal tổng quát |
| đảo dấu vững nhất ở color variegation (4/4 họ learner, 7/7 định nghĩa) | size đảo dấu vững sau fine-tune (CI của M2 chứa 0; 5/7 định nghĩa) |
| ICDL tránh dự đoán ngoài tập định danh, an toàn khi s giả định ≤ s thật *(không còn dùng, Mục 33)* | ICDL vượt ERM hay vượt M2 |
| thêm cấu trúc cho ℋ làm hẹp khoảng nhưng có thể làm mất coverage | ℋ theo tầng cho cận đáng tin trên ISIC-2024 |
| PAD-UFES phù hợp với biên của Theorem 1 | PAD-UFES chứng minh ICDL tổng quát hoá *(ICDL không còn dùng, Mục 33)* |
| M0 − M2 ≈ độ dốc xác minh lành (xấp xỉ, phần dư −0.11 đến +0.19) | đồng nhất thức đó đúng chính xác với learner một concept |

## 6. Kết quả then chốt đã khóa (nguồn)

| Kết quả | Giá trị | Nguồn |
| --- | --- | --- |
| Theorem 1, sai số đồng nhất thức tối đa | 1.8e-15 trên 20,000 mô hình | `vr1_reversal_theory.json` |
| Theorem 2, log-tuyến tính / sàn s ≥ 0.5 | sai số 1.1e-16 / 0.022, khớp đảo dấu 100% / 100% | `vr1_reversal_theory.json` |
| Phase diagram | 648 điểm: 469 đảo dấu, 128 suy giảm, 51 khuếch đại; khớp 0.998, từ quan sát 0.995, MLP 24/24 | `vr2_phase_diagram.json` |
| Đảo dấu learner, head tabular | color +1.02 [0.76, 1.25] / −0.95 [−1.07, −0.83] | `vr9_closing.json` |
| PAD-UFES | 10/11 suy giảm, 0 đảo dấu; color ảnh θ = 2.01, log B = 0.75 | `vr6_pad_boundary.json` |
| Fine-tune | Trường hợp B; readout chung 0/4 đảo dấu | `vr5_representation.json` |

## 7. Phân tích kiểm chứng claim sau khóa (post-lock claim validation), 2026-09-25

Các phân tích này kiểm các giải thích thay thế. Chúng KHÔNG đổi estimand chính, concept, định nghĩa tertile hay quần thể test đã khóa, và không đổi outcome chính dựa trên kết quả của chúng.

| Phân tích | Mục đích | Script / đầu ra |
| --- | --- | --- |
| Đối chứng khớp cỡ mẫu và số lớp, 20 lần lặp, 3 nguồn lành (ngẫu nhiên / gắn cờ / đã xác minh) | loại giải thích do cỡ mẫu; đo biến thiên tập huấn luyện | `vr12_claim_validation.py --parts a` → `vr12_claim_validation.json` |
| Đồng thuận định lượng: độ dốc hiệu logit M0 − M2 so với độ dốc xác minh lành, từng concept riêng (chính) và mô hình chung (độ nhạy) | nâng bằng chứng từ khớp dấu lên khớp định lượng | `vr12_claim_validation.py --parts b` → `vr12_quantitative.json` |
| Đổi head trên encoder fine-tune, 5 seed (thêm seed 3, 4) | định vị cơ chế; bằng chứng, không phải chứng minh | `vr13_headswap.py` → `vr13_headswap.json` |
| Learner M0/M2 trên PAD-UFES-20 | kiểm chuỗi lý thuyết → learner trên cohort thứ hai | `vr12_claim_validation.py --parts c` → `vr12_claim_validation.json` |

Không làm: learner ISIC-2019 (nhiễu với dịch chuyển miền), thêm kiến trúc hay loss, cố chứng minh representation reversal.

Cập nhật claim được phép: đồng thuận định lượng chỉ gần 1:1 cho learner đặc trưng đóng băng (hệ số hiệu chuẩn 1.13 và 1.15); fine-tune khuếch đại (3.18), linear probe thu nhỏ (0.63). Mô hình chung năm concept khớp kém (r từ 0.21 đến 0.89), nên thang từng concept riêng là thang so sánh hợp lệ, trùng estimand chính.

## 8. Vòng kiểm chứng thứ hai (2026-09-25)

Không đổi estimand chính, concept, tertile hay quần thể test. Thuật ngữ được khóa lại:
- θ_k: mục tiêu bệnh (log OR_D), không định danh điểm.
- Δ_{m,k}: tương phản học được.
- learner reversal: dấu Δ_M0 ≠ dấu Δ_M2 (quan sát được; nguyên nhân là chính sách chọn mẫu, can thiệp được).
- disease-relative reversal: dấu Δ_M2 ≠ dấu θ_k; chỉ khẳng định khi tập định danh xác định dấu θ_k (Proposition 2, s_min).

Đánh số trong bài: Proposition 1 = khoảng cách learner (mới, chính xác, phi tham số): logit f0 − logit f2 = log P(S=1|x,Y=0); Theorem 1 = điều kiện đảo dấu (hệ số thiên lệch chọn lọc kinh điển); Theorem 2 = learner logistic dưới LR log-tuyến tính; Proposition 2 = cận RR_D; Proposition 3 = khoảng của B; Proposition 4 = khoảng cấp tổn thương.

| Phân tích | Script / đầu ra |
| --- | --- |
| Proposition 1 trên dữ liệu, sau hiệu chỉnh Platt, ĝ cùng lớp MLP | `vr17_joint_bootstrap.py` (phần 1) → `calibrated_bridge` |
| Bootstrap đồng thời train + test, 200 lần, 2 họ chính, có Bonferroni | `vr17_joint_bootstrap.py` (phần 2) |
| Can thiệp liều chọn lọc η trên tổn thương lành | `vr15_dose_response.py` |
| Trong / giữa bệnh nhân, theo cơ sở, vùng hỗ trợ | `vr16_mechanism.py` |
| Ngữ nghĩa nhãn ISIC-2024 | bài mô tả SLICE-3D: tile không gắn báo cáo giải phẫu bệnh được gán "benign NOS" |

Claim không được phép: "B quan sát được" (chỉ B_V và g quan sát được); "A = 1 chính xác" với PAD (chỉ với chẩn đoán được ghi nhận); "rules out"; phân rã nhân quả head/encoder duy nhất; hệ số khớp độ lớn đúng cho learner phi tuyến.

## 9. Vòng kiểm chứng thứ ba (2026-09-25)

Không đổi concept, tertile, quần thể test hay họ learner. Các thay đổi dưới đây được viết vào code trước khi chạy vòng này (kết quả tạm thời của vùng hỗ trợ được xem trong lúc chạy, không làm thay đổi thiết kế):
- Estimand bệnh chính chuyển sang thang của learner: ψ_k = E[logit p | t=1] − E[logit p | t=0] (Proposition 2 mới, tập định danh sắc). θ_k = log OR_D chỉ còn là đối tượng kinh điển của Lemma 1.
- Proposition 1 viết ở dạng tổng quát theo biến chọn mẫu R (r₁ hằng số, r₀(x)); M2 và liều η là hai trường hợp riêng. Dạng theo input cho learner ảnh (xấp xỉ chuẩn).
- Đánh số: Proposition 1 = offset chọn mẫu; Lemma 1 = hệ số chọn lọc (Theorem 1 cũ); Lemma 2 = learner logistic (Theorem 2 cũ); Proposition 2 = tập định danh ψ. Cận RR_D, khoảng B, khoảng cấp tổn thương chuyển vào phụ lục (S1).
- Suy diễn chính: 6 so sánh (3 concept chính × 2 họ đặc trưng đóng băng), 1,000 lần bootstrap đồng thời train + test có huấn luyện lại, Bonferroni phân vị ở mức 1 − 0.05/6. Robust ⇔ khoảng Bonferroni của Δ_M0 và Δ_M2 nằm hai phía của 0. Concept phụ: khoảng 95%, ngoài họ bội.
- Vùng hỗ trợ: ba ngưỡng σ̂ (phân vị 1, 5, 10 trong tổn thương đã xác minh ở train) là phân tích độ nhạy; báo cáo cả khi reversal không giữ.

| Phân tích | Script / đầu ra |
| --- | --- |
| Bootstrap chính, ψ, điểm tới hạn s*, vùng hỗ trợ | `vr19_primary_bootstrap.py` → `vr19_primary_bootstrap.json`, `vr19/` |
| Liều η đã hiệu chỉnh, dự đoán theo input, ESS; nhánh cùng cỡ với dự đoán định lượng | `vr21_dose_calibrated.py` |
| Proposition 1 cấp tổn thương, 200 lần bootstrap đồng thời | `vr22_pointwise_bridge.py` |
| Không đồng nhất giữa cơ sở (DL, I²), bỏ từng cơ sở, rà soát concept trùng, rà soát PAD | `vr20_audit.py` |
| Mô phỏng Proposition 2 (oracle, plug-in, concept tương quan) | `vr23_psi_sim.py` |
| Kiểm ký hiệu P1.4 (offset tổng quát); 30 unit test | `vr10_symbolic.py`, `test_reversal_theory.py` |

Claim không được phép thêm: reversal bên trong vùng hỗ trợ của tổn thương đã xác minh (Δ_M0 co về 0 ở đó); độ dốc liều "khớp" với dự đoán cho mọi concept (chỉ trong khoảng 25 percent cho color); "B_V ổn định giữa cơ sở" (I² lớn).

**Kết quả cuối vòng ba (2026-09-25, B = 1.000).** Bền sau Bonferroni: 2/6 ô chính (color và size với đặc trưng ảnh). Color với đặc trưng bảng chỉ bền ở mức 95% (khoảng Bonferroni của Δ_M0 là [−0,11; 2,06]). Khoảng của khoảng cách Δ_M0 − Δ_M2 loại trừ 0 ở 10/10 ô. s* của color: 0,42 (bảng) và 0,50 (ảnh); phân vị 95: 0,77 và 0,79. Vùng hỗ trợ: M2 âm ở 18/18, khoảng M0 chạm 0 ở 15/18. Độ dốc từng tổn thương 0,89 [0,67; 1,09] (bảng), 0,86 [0,66; 1,08] (ảnh). Không được viết "bền trong cả hai họ" cho color.

## 10. Vòng kiểm chứng thứ tư (2026-09-25)

Không đổi concept, tertile, quần thể test, họ learner hay quy tắc robust. Các phân tích dưới đây được thêm SAU khi đã thấy kết quả chính; chúng là chẩn đoán bổ sung, không phải phân tích chính đã khóa.
- Proposition 1 phát biểu trực tiếp trên input của learner: r_y(x̃) = P(R=1 | Y=y, x̃). Bước lấy trung bình r₀(x̃) = E[r₀(X) | x̃, Y=0] chỉ đúng khi R ⟂ X̃ | (X, Y).
- Giả định sàn của Proposition 2 là sàn THEO TỪNG ĐIỂM s(x̃) ≥ s_min, không phải tỉ lệ ác tính được xác minh. Trên ISIC chỉ có tập plug-in (q̂ = M0 hiệu chỉnh), không phải tập định danh quần thể.
- Bootstrap chính mở rộng lên 5.000 lần mỗi họ (vr19, cùng quy tắc). Thêm bootstrap lấy lại cả val (vr24, 500 lần), sai số Monte Carlo và biến cố đồng thời ψ_L > 0 và Δ_M2 < 0 (vr29).
- s* điểm = trên đường ψ_L trung bình qua seed (không còn lấy max qua seed).
- Liều chọn mẫu chính: lấy mẫu Poisson với π_η = min{1, κ exp(η z)} biết chính xác (vr26); thiết kế Gumbel (vr21) thành phụ, có định lượng độ lệch xác suất đưa vào.

| Phân tích | Script / đầu ra |
| --- | --- |
| Bootstrap lấy lại train, val, test; s* Platt/isotonic; s* trong vùng hỗ trợ; biến cố đồng thời | `vr24_full_bootstrap.py` |
| Độ nhạy s* theo hiệu chỉnh và nuisance; hai sàn | `vr25_psi_sensitivity.py` |
| Liều Poisson mọi ô, đường học 320/1.000/3.000, kiểm Gumbel | `vr26_dose_poisson.py` |
| Hồi quy từng tổn thương hiệu chỉnh sai số trong biến (biến công cụ từ hai nửa) | `vr27_bridge_eiv.py` |
| Mô phỏng căng thẳng Proposition 2 (sàn phóng đại, kịch bản đối nghịch, MLP + Platt) | `vr28_psi_stress.py` |
| Sai số Monte Carlo của đầu mút Bonferroni, phân phối s*, biến cố đồng thời | `vr29_bootstrap_audit.py` |

Kết quả chốt (trừ vr19/vr29 đang chạy tới B = 5.000): nhãn robust không đổi khi lấy lại val. s* color điểm 0,38 (bảng), 0,49 (ảnh); cận một phía 95% khi lấy lại val: 0,82 cả hai. s* theo cách ước lượng q: 0,28–0,39 (bảng), 0,48–0,58 (ảnh) qua các cách hiệu chỉnh; gradient boosting nâng lên 0,86 / 0,76; M0 ảnh không hiệu chỉnh cho 0,17. Trong vùng hỗ trợ s* tăng (bảng 0,72 rồi không đạt; ảnh 0,71 / 0,95 / 0,86). Liều Poisson: tỉ số quan sát/dự đoán 1,18–1,30 (bảng), 0,89–1,01 (ảnh); đường học bảng 1,30 → 1,15 → 1,04. Hồi quy từng tổn thương sau hiệu chỉnh: 1,33 [1,01; 1,69] (bảng), 1,32 [0,92; 1,75] (ảnh). Mô phỏng căng thẳng: sàn hợp lệ không bao giờ chứng nhận sai dấu; sàn phóng đại trong kịch bản đối nghịch chứng nhận sai dấu 20% (oracle), tới 14% (ước lượng).

Claim không được phép thêm: s* là đại lượng được định danh từ cohort; phân vị 95 của s* là cận tin cậy (chỉ là ngưỡng ổn định bootstrap; cận một phía báo riêng); "sàn phóng đại vẫn an toàn"; "độ dốc từng tổn thương ≈ 1 chứng minh identity"; "tỉ lệ ác tính được xác minh ≥ s_min" thay cho sàn theo từng điểm; "cơ chế lâm sàng" từ phân tích trong/giữa bệnh nhân.

**Chốt B = 5.000 (2026-09-26).** Nhãn robust không đổi: Bonferroni cho color và size với đặc trưng ảnh; color với đặc trưng bảng chỉ ở mức 95% (Δ_M0 Bonferroni [−0,15; 2,08]). Sai số Monte Carlo của đầu mút tối đa 0,06; mỗi nhãn được lặp lại ở ≥ 99% lần lấy lại. Phân vị 95 của s* color: 0,79 (bảng), 0,80 (ảnh).

## 11. Vòng kiểm chứng thứ năm (2026-09-26)

Tiêu đề: "Causal Analysis of Learning Reversal under Selective Verification in Skin Cancer Classification". Không đổi quy tắc robust chính (vr19, B = 5.000). Mọi phân tích dưới đây thêm sau khi đã thấy kết quả chính.

| Phân tích | Script |
| --- | --- |
| Bootstrap lấy lại train, val, test (1.000/họ) với ba q̂ cùng tiêu chí (MLP-Platt, MLP-isotonic, GBM-Platt), chẩn đoán q̂ | `vr30_q_bootstrap.py` |
| Liều Poisson 20 lần lặp, m_k bằng ridge và MLP, đường học 320/1.000/3.000, độ lớn tràn sang | `vr32_dose_nuisance.py` |
| Cầu nối từng tổn thương với ĝ bằng GBM và trên vùng hỗ trợ | `vr33_bridge_alt.py` |
| Bán mô phỏng trên input thật của ISIC | `vr34_semisynth.py` |
| RR biên từ số đếm, bootstrap cụm bệnh nhân | `vr35_marginal_rr.py` |
| Lấy mẫu con một nửa bệnh nhân không hoàn lại | `vr36_subsample.py` |

Kết quả chốt: lấy lại cả val làm color (ảnh) mất nhãn Bonferroni (Δ_M0 [−0,01; 2,29]), chỉ còn 95%; lấy mẫu con giữ mọi nhãn và hẹp hơn. s* điểm của color: 0,38 / 0,28 / 0,75 (bảng; Platt / isotonic / GBM), 0,49 / 0,58 / 0,84 (ảnh); sàn bootstrap Platt 0,82 cả hai; biến cố đồng thời tại 0,8: 940 và 931 trên 1.000. GBM khớp test kém nhất. Liều bảng: tỉ số 1,24 → 1,14 → 1,01 [0,95; 1,06]; ảnh 0,99 với n = 320 nhưng 0,70–0,72 với 1.000–3.000 (hai đặc tả m_k trùng nhau). Bán mô phỏng: không chứng nhận sai dấu tại sàn thật, bao phủ 79–96%, ψ_L plug-in lệch xuống; độ dốc cầu nối khi identity đúng: trung vị 0,83 / 0,97. RR biên (cohort, từ số đếm): 1,97 [1,48; 2,59], sàn 0,51, một phía 0,64.

Claim không được phép thêm: một ngưỡng 0,82 chung cho đảo dấu so với bệnh; "dữ liệu xác lập đảo dấu so với bệnh"; độ lớn liều của learner ảnh; độ dốc IV là độ dốc thật; ψ của hai họ là cùng một estimand; RR biên kiểm chứng ψ.

## 12. Vòng kiểm chứng thứ sáu (2026-09-26)

Phân tích thêm sau khi đã thấy kết quả chính: `vr37_overlap_sigma.py` (overlap theo ba ước lượng σ), `vr38_logit_tail.py` (cơ chế đuôi logit), `vr34_semisynth.py gbm` (DGP dựa trên GBM, cầu nối với ĝ GBM), `vr35_marginal_rr.py` (biến cố đồng thời ở mức liên hệ biên).

Sửa định nghĩa: phân vị 95 của s* coi lần lặp không có s* là "trên 1" (phân vị không nội suy), nên bằng đúng sàn bootstrap (ψ_L > 0 ở ≥ 95% lần lặp). Áp dụng cho vr19, vr29, vr30.

Kết quả chốt: overlap phụ thuộc σ̂ (13–31% tổn thương đổi nhóm; M2 luôn âm; color bền ở 1–3/3 ngưỡng tùy σ̂). Đảo dấu ở mức liên hệ biên (cohort): 1.913/2.000 lần lặp tại sàn 0,65; test riêng: sàn 0,95. Cơ chế: Platt và isotonic cùng kỳ vọng ~25–27 sự kiện ở tertile dưới nhưng trung bình logit q lệch 1,48; GBM sai ngay ở mức tertile (34,4/36,7 so với 25/47). Bán mô phỏng chéo DGP: không chứng nhận sai dấu; tỉ lệ chứa 62–96%, GBM thấp nhất; độ dốc cầu nối với ĝ GBM 1,35 (bảng), 0,96–0,98 (ảnh).

Claim không được phép thêm: "đảo dấu chủ yếu dựa vào tổn thương ít được sinh thiết" (phụ thuộc σ̂); ô robust mới từ lấy mẫu con; độ lớn cầu nối qua mọi lớp ĝ; "coverage" cho bán mô phỏng; "its cause, the training selection".

## 13. Vòng kiểm chứng thứ bảy (2026-09-26)

Phân tích thêm sau khi đã thấy kết quả chính: `vr39_seed_variance.py` (200 lần lặp đầu của vr19 mỗi họ, thêm hai seed trên cùng mẫu bệnh nhân), `vr34_semisynth.py local` (sàn bị vi phạm ở 30% tổn thương có xác suất xác minh tổng thể thấp nhất, s = 0,20), `vr35_marginal_rr.py` mở rộng (A lớn nhất đạt 95% và B_V cấp cohort; các số cũ không đổi).

Định nghĩa: mục tiêu của bootstrap là tương phản của thuật toán huấn luyện lấy trung bình theo tính ngẫu nhiên (seed b ở lần lặp b); dấu dương của ψ_k chỉ cần sàn ở tertile dưới; ở mức liên hệ biên, RR_D > 1 ⇔ A < RR_Y, và sàn π₀¹ ≥ s ở tertile dưới đủ để A ≤ 1/s. Thuật ngữ: learner reversal, learner-scale disease-relative reversal, marginal association reversal.

Kết quả chốt: seed chiếm 17–64% phương sai bootstrap một seed; khoảng trung bình ba seed rộng 74–98% khoảng một seed (khoảng một seed thận trọng). Sàn vi phạm cục bộ: không chứng nhận sai dấu; tỉ lệ chứa oracle 50–75%, plug-in 62–92%. Liên hệ biên (cohort): sàn tertile dưới 0,65 ⇔ A ≤ 1,55; B_V = 4,96 [3,94; 6,25]. σ theo input của learner: color mất đảo dấu ở ngưỡng 5 và 10 (M0 âm, −0,82 đến −0,29); size ảnh bền mọi ngưỡng, mọi σ̂. Size mất đảo dấu dưới định nghĩa slope (ảnh −0,02; trong bệnh nhân +0,01).

Claim không được phép thêm: 0,65 là ngưỡng lâm sàng đã xác nhận; kết quả biên là xác nhận độc lập; một khoảng 0,28–0,84 chung cho hai họ; "weakly estimable" như kết quả hình thức; clinical verification là nguyên nhân đã được can thiệp; size bền theo mọi định nghĩa concept.

## 14. Vòng kiểm chứng thứ tám (2026-09-26)

Phân tích thêm sau khi đã thấy kết quả chính: `vr39_seed_variance.py` mở rộng tới 1.000 lần lặp mỗi họ với ba seed (bootstrap trực tiếp trung bình ba seed); `vr40_support_composition.py` (trọng số hóa vùng hỗ trợ về phân phối năm concept của toàn quần thể trong từng tertile; tương phản cân bằng theo concept khác như chẩn đoán phụ); `vr41_marginal_site.py` (liên hệ biên theo cơ sở, chuẩn hóa theo cơ sở, bỏ từng cơ sở; mốc gradient logit và Fig. S4).

Định nghĩa: đối tượng suy luận chính là quy trình huấn luyện một seed ngẫu nhiên; ước lượng điểm ba seed nhắm cùng kỳ vọng. "Bonferroni-robust" chỉ trong họ sáu so sánh lập sau khi xem kết quả, định nghĩa tertile, val cố định. σ̂ khớp lý thuyết là perceptron trên input của learner; σ̂ GBM bảng là định nghĩa lâm sàng chung. GBM cho q là đặc tả kiểm tra sức chịu, không phải ngưỡng có hỗ trợ thực nghiệm. "Bootstrap stability threshold" thay "bootstrap floor".

Kết quả chốt: nhãn ba seed trùng nhãn một seed và nhãn chính ở cả sáu ô. Trọng số hóa thành phần không khôi phục Δ_M0 của color trong vùng hỗ trợ ở cả 9 thiết lập (bảng −0,44 đến +0,78; ảnh −0,82 đến +1,00; toàn quần thể +1,02 và +1,64); M2 sau trọng số −1,25 đến −0,65. Tương phản cân bằng theo concept khác: M2 color −0,42 (bảng), −0,07 (ảnh). Liên hệ biên chuẩn hóa theo cơ sở: RR 2,05 [1,56; 2,75], sàn 0,62; bỏ từng cơ sở 0,40–0,76; hai cơ sở nhiều ca ác tính nhất RR 1,26 và 1,31 (sàn điểm 0,79 và 0,76). Mốc logit: π₀¹ ≥ 0,56 (color), 0,48 (size); mốc tỉ số bất khả khi π₀¹ > 0,20.

Claim không được phép thêm: M2 ngoại suy là nguyên nhân mất đảo dấu trong vùng hỗ trợ; khoảng một seed "thận trọng"; Bonferroni là suy luận xác nhận; B_V "as strongly" là cùng mức phụ thuộc; khoảng sàn qua các q̂ là khoảng bất định; tương phản concept là hiệu ứng khi giữ concept khác cố định.
Rà soát sau vòng 8: σ̂ GBM bảng gọi là "common" (không còn "primary"); ký hiệu điểm tới hạn viết s∗; Δ_q là tương phản của M0 đã hiệu chỉnh trong xấp xỉ s∗ ≈ exp(−Δ_q).

## 15. Vòng kiểm chứng thứ chín (2026-09-26)

Sửa lý thuyết: Proposition 2 phát biểu dạng tổng quát ψ_k = E[a_k(X̃) logit p(X̃)], a_k = P(t=1|x̃)/P(t=1) − P(t=0|x̃)/P(t=0); tập sharp chọn đầu mút theo dấu a_k. Công thức theo tertile quan sát là sharp khi t là hàm của x̃ (họ bảng: năm concept nằm trong input) và là cận ngoài hợp lệ cho họ ảnh. Sàn cho dấu dương chỉ cần nơi a_k < 0 (với công thức tertile: trên input xuất hiện ở tertile dưới). Phân tích thêm: `vr42_sharp_weighted.py` (mô phỏng lý thuyết; cận sharp plug-in với â_k ước lượng chéo trên test).

Kết quả chốt: bảng: hai công thức trùng nhau (s∗ 0,38/0,54/0,61; dấu â khớp 100%). Ảnh: cận sharp plug-in hạ s∗ color 0,49 → 0,29, size 0,50 → 0,24, contrast 0,64 → 0,55, nhưng dấu â khớp tertile quan sát chỉ 74–87%; dấu sai làm tập quá hẹp nên báo cận ngoài. Trọng số site trong vr41 là một phân phối chung cho hai tertile (đã kiểm tra code). Tương phản cân bằng: chỉ color bảng giữ dấu tách biệt.

Nhãn: "Bonferroni sign-separated" thay "Bonferroni-robust". Estimand Δ lấy kỳ vọng theo tính ngẫu nhiên của huấn luyện; là tương phản biên tertile.

Claim không được phép thêm: tập sharp cho họ ảnh theo công thức tertile; sàn "chỉ trên tertile dưới" cho họ ảnh ngoài nghĩa input xuất hiện ở tertile dưới; tương phản concept là hiệu ứng riêng của concept; kết quả biên áp dụng cho site mới.

## 16. Vòng kiểm chứng thứ mười (2026-09-26)

Không chạy thêm thí nghiệm. Sửa lập luận: tỉ lệ khớp giữa dấu â_k và tertile quan sát không đo độ chính xác dấu của a_k (khi t không là hàm của x̃, dấu a_k không nhất thiết trùng tertile của từng tổn thương). Lý do giữ cận ngoài cho họ ảnh: tập sharp cần dấu thật của a_k, thay bằng ước lượng thì chưa có tính hợp lệ mẫu hữu hạn. Kết quả trọng số ước lượng (s∗ 0,29 cho color ảnh) là thăm dò. Thuật ngữ: "sharp population identified set" (a_k thật), "stratum-based outer set", "estimated-weight approximation to the sharp set". Tương phản cân bằng: khoảng có điều kiện trên learner, không thuộc phân tích bội chính. Sàn 0,62 chuẩn hóa theo site: cho hỗn hợp site quan sát dưới sàn chung giữ trong từng site. GBM cho q: đặc tả độ nhạy, không phải lý do loại bỏ.

Claim không được phép thêm: 79% là độ chính xác dấu; tập trọng số ước lượng là sharp; "Selection associated with clinical verification" như kết luận nhân quả về quyết định sinh thiết.

## 17. Vòng kiểm chứng thứ mười một (2026-09-26)

Suy luận chính của Table 1 đổi sang bootstrap của đúng thống kê ước lượng điểm: trung bình ba seed, 1.000 lần lặp mỗi họ (`vr43_three_seed_primary.py`, dùng lại các lần huấn luyện của vr19 và vr39, không huấn luyện thêm). Phân tích một seed 5.000 lần là kiểm tra độ phân giải cao cho quy trình một seed ngẫu nhiên. Nhãn trùng nhau ở cả mười ô. Sai số Monte Carlo của đầu mút Bonferroni tối đa 0,11; nhãn color bảng (đầu mút dưới Δ_M0 −0,01) chỉ tái lập ở 56% lần lấy lại Monte Carlo. Kết quả trọng số ước lượng (0,29) chỉ ở phụ lục. Cách diễn đạt: "does not identify or validate transport to a new site".

## 18. Vòng kiểm chứng thứ mười hai (2026-09-27)

Bootstrap ba seed chính (Table 1) mở rộng từ 1.000 lên 5.000 lần lặp mỗi họ: `vr39_seed_variance.py` huấn luyện hai seed thêm cho b = 1000..4999 trên đúng mẫu bệnh nhân của vr19 (driver `run_round12.sh`, `run_round12b.sh`, `run_round12c.sh`), rồi `vr43_three_seed_primary.py` tính lại; kết quả 1.000 lần giữ ở `vr43_three_seed_primary_B1000.json`. `vr39_seed_variance.json` (Table S14) nay tính trên 5.000 lần lặp.

Quy tắc Monte Carlo (đặt trong vòng này, sau khi đã xem kết quả 1.000 lần): nhãn gọi là "resolved" khi được tái lập ở ≥ 95% trong 2.000 lần lấy lại các lần lặp đã lưu; ngược lại báo "unresolved", không báo như một kết luận chắc chắn.

Kết quả chốt: 2/6 ô Bonferroni sign-separated và resolved (color ảnh, size ảnh; tái lập 100%). Color bảng: đầu mút dưới Bonferroni của Δ_M0 là +0,01, tách dấu trên toàn bộ 5.000 lần nhưng chỉ tái lập 72% → unresolved. Ba ô còn lại "no", resolved. Sai số MC tối đa của đầu mút 0,07. Một seed 5.000 lần: color bảng [−0,15; 2,08] (no); các ô khác trùng nhãn.

Thuật ngữ: population tipping floor (Proposition 2), plug-in point tipping floor, bootstrap stability threshold; Table S39 và mục S7 gọi là "plug-in bounds". Câu overlap: "was not restored after standardizing the supported lesions on the five measured concepts under this weighting model".

Claim không được phép thêm: "3 of 6 cells" hoặc color bảng là Bonferroni sign-separated; ngưỡng 0,65 như sàn chính trong Conclusion; bootstrap stability threshold là sàn được định danh.

## 19. Vòng kiểm chứng thứ mười ba (2026-09-27)

Không huấn luyện thêm. `vr44_dose_estimand.py` định nghĩa và ước lượng estimand can thiệp τ_j(η₁, η₀) = E_ξ[Δ_j(ξ; η₁) − Δ_j(ξ; η₀)] từ các lần lặp đã lưu của vr32 (ghép cặp: ác tính train/val và seed cố định qua η; nhãn âm train và val rút theo η). `vr45_support_retention.py` lưu tỉ lệ tổn thương test giữ lại ở ngưỡng hỗ trợ để bài dựng lại được từ repo mà không cần `vl_nuisance.npz`.

Kết quả chốt: τ̂(1, −1) của concept được chọn: bảng −5,29 đến −3,53, ảnh −2,65 đến −1,22; mọi khoảng 95% < −1,15; đổi dấu trong cùng lần lặp 118/120. Khoảng chỉ phản ánh tính ngẫu nhiên của huấn luyện trên cohort cố định.

Trình bày: Proposition 2 viết trực tiếp ψ_L = E[a_k·L], ψ_U = E[a_k·H] (L chọn logit q khi a_k ≥ 0); công thức theo tertile là Corollary. "Sharp" chỉ tương đối với mô hình phi tham số của dữ liệu quan sát với Y = D·S và sàn theo điểm. Phân tích biên là mục IV-G riêng, không phải ước lượng hay kiểm tra ψ. Tên ngưỡng biên: "95 percent resampling stability threshold". Chuẩn hóa theo site là estimand hỗn hợp. Ghi rõ trong III-G: thống kê bootstrap chính đổi từ một seed sang trung bình ba seed sau khi xem kết quả.

Claim không được phép thêm: τ̂ có khoảng theo bệnh nhân; learner reversal là hiệu ứng của quy tắc chọn mẫu; kết quả biên xác nhận Proposition 2; đảo dấu biên đúng ở từng site.

## 20. Vòng kiểm chứng thứ mười bốn (2026-09-27)

Thí nghiệm liều chạy lại (`vr46_dose_fixed_val.py`, driver `run_round14.sh`) để can thiệp CHỈ lên tập huấn luyện: validation (ác tính và nhãn âm rút đều) cố định trong mỗi lần lặp, dừng sớm và Platt trên cùng tập đó; số ngẫu nhiên chung U_i cho việc chọn nhãn âm qua các mức η; tập ác tính train và seed dùng chung. Estimand: τ_j(η₁, η₀) = E_ω[Δ_j(η₁, ω) − Δ_j(η₀, ω)], có điều kiện trên cohort, split, validation và quần thể test.

Kết cục chính là tương phản logit thô (đối tượng của Proposition 1). Platt trên validation cố định nhắm phân phối chưa chọn; ở η = 1 hệ số Platt âm ở 29/200 lần khớp (không có ở mức khác), nên tương phản hiệu chỉnh chỉ báo ở phụ lục. Quyết định này đặt sau khi xem kết quả.

Kết quả chốt (n = 320): đường trung bình qua 0 ở 6/6; đổi dấu trong cùng lần lặp 120/120; lan sang đúng hướng 29/30; tỉ số quan sát/dự đoán Bayes-tối-ưu: bảng 0,99–1,14, ảnh 0,88–1,10; τ̂(1, −1) bảng −4,72 đến −2,59, ảnh −3,04 đến −1,11, mọi khoảng 95% < −0,99. Đường học color bảng: 0,99 → 0,93 → 0,86 (320 → 1.000 → 3.000), nên KHÔNG còn nói độ lớn tiến về dự đoán khi mẫu tăng. Thiết kế liều chung train+validation (vr32, vr44, vr21, vr26) giữ ở phụ lục như hiệu ứng của quy tắc chọn dữ liệu phát triển chung.

Claim không được phép thêm: τ là hiệu ứng siêu quần thể; khoảng của τ̂ phản ánh lấy mẫu bệnh nhân; độ lớn khớp chính xác với learner hữu hạn; tương phản hiệu chỉnh trên validation cố định là kết cục chính.

## 21. Rà soát trình bày (2026-09-27)

Không chạy thêm phân tích. Năm lượt rà soát: bỏ lặp giữa các mục (đoạn "Why two concepts", MC SE lặp giữa chữ và chú thích Table 1, số 0,84 lặp, hai câu cùng ý ở IV-D, hai dòng Table 2 trùng IV-C, định nghĩa ngưỡng ổn định lặp trong chú thích Table 3); IV-D viết lại gọn; IV-F đổi tên "Learner-scale disease target"; Discussion và Conclusion rút gọn, tách rõ hai estimand về bệnh. Sửa: Δ_j(η, ω) là tương phản của một lần khớp; định nghĩa f₀, f₂; "Platt applied to M0 and M2"; nhãn "exact" trong bảng thiết kế liều chung đổi thành "Bayes-optimal shift". Các số không đổi.

## 22. Vòng kiểm chứng thứ mười lăm (2026-09-27)

Không chạy thêm thí nghiệm. Kết quả nhân quả chính của thí nghiệm liều là τ̂(1, −1); "qua 0" chỉ khẳng định ở cỡ 320 nhãn âm (gần cỡ huấn luyện của M2). Với 3.000 nhãn âm, color ảnh có τ̂ = −1,79 [−2,05; −1,51] nhưng đường trung bình không qua 0 (đổi dấu 8/20). Tỉ số quan sát/dự đoán trên logit thô chỉ là mô tả (logit mạng hữu hạn không nằm trên thang log-odds quần thể). τ được định danh bởi thiết kế; Proposition 1 chỉ dự đoán hướng của dịch chuyển Bayes-tối-ưu. Validation cố định chỉ dùng cho dừng sớm; hiệu chỉnh không thuộc kết cục chính. "Post-inspection" ghi ngay ở lần đầu trình bày thí nghiệm (Abstract, Contribution 2).

Claim không được phép thêm: tỉ số quan sát/dự đoán là ước lượng tỉ lệ hiệu ứng nhân quả; "qua 0" ở mọi cỡ mẫu; Proposition 1 là lý do τ được định danh.

## 23. Vòng kiểm chứng thứ mười sáu (2026-09-27)

Không chạy thêm thí nghiệm; chỉ sửa cách diễn đạt. Logit thô của mạng hữu hạn "need not equal the Bayes-optimal log-odds of the selected training distribution" (không nói "không nằm trên thang log-odds"); tỉ số quan sát/dự đoán "does not test the magnitude predicted by Proposition 1". Câu kết thu hẹp về "learned concept contrast". IV-D: "coincided with", không "reflects"; hạn chế vùng hỗ trợ không định danh nguyên nhân. Tag v1.0-submission (d20501c) đã chứa vr46; sẽ dời tag khi đẩy bản mới.

## 24. Vòng kiểm chứng thứ mười bảy (2026-09-27)

Không chạy thêm thí nghiệm. Câu đầu Abstract giữ phân biệt D, S, Y = D·S: bệnh chỉ được xác nhận ở tổn thương sinh thiết, tổn thương chưa xác minh vào huấn luyện như nhãn âm ghi nhận; III-A: "disease is missing not at random among unverified lesions" (nhãn Y không thiếu). Tiêu đề IV-B: "Controlled selection of recorded negatives can induce the reversal". Bảng tái lập S8 đối chiếu với tệp thật trong repo; các .npz và checkpoint ghi rõ "not distributed".

## 25. Vòng kiểm chứng thứ mười tám (2026-09-27)

Không chạy thêm thí nghiệm. III-C: "For the Bayes-optimal learners, a reversal occurs exactly when…". Mọi chú thích hình và bảng (bài chính và phụ lục) chỉ còn một câu; phần mô tả chuyển vào bài, ngay trước bảng/hình ở phụ lục. Hình phụ lục đánh số lại theo thứ tự xuất hiện (phase diagram S1, fine-tune S2, logit benchmark S3, constrained learner S4) và đổi tên tệp tương ứng. Fig. 1(b) và Fig. 3(b) nay được nhắc trong phần chữ. Thêm trích dẫn cho Platt, isotonic, gradient boosting, percentile bootstrap (bài chính) và danh mục tài liệu phụ lục (Kish, DerSimonian-Laird, Kool, Kull, Meurer, Politis). Release v1.1-submission đã kiểm tra đầy đủ; bản này trích v1.2-submission.

## 26. Vòng kiểm chứng thứ mười chín (2026-09-27)

Không chạy thêm thí nghiệm. Nguồn định danh của τ: nhà phân tích trực tiếp thực thi từng quy tắc chọn mẫu trên cùng ω (không nói "assignment of η"); sửa đồng bộ ở III-B, Introduction, Conclusion. Mười chú thích bảng phụ lục dài hơn 14 từ được rút gọn, bổ sung vào câu chú giải trước bảng. Release v1.2-submission đã kiểm tra từ GitHub (đủ vr46, analysis_lock, vl_split; bảng S8 không thiếu tệp; dựng lại không đổi). Bài trích v1.3-submission.

## 27. Vòng kiểm chứng thứ hai mươi (2026-09-27)

Không chạy thêm thí nghiệm. Trong vr46, tập validation được rút lại ở mỗi lần lặp và dùng chung cho mọi mức η: ω nay gồm cả "validation-set draw used for early stopping"; τ và các khoảng của nó có điều kiện trên cohort, patient split và quần thể test (không còn "conditional on the validation set"); η không đổi validation, nên vẫn là training-selection effect. "Fixed validation set" trong thí nghiệm liều đổi thành "replicate-specific validation set shared across doses". Kết luận Table 1 vẫn có điều kiện trên tập validation thực tế (đúng). Theo quyết định của tác giả: tên hình/bảng giữ một câu; lưu ý suy diễn đặt thành đoạn "In Table x, …"/"In Fig. x, …" ngay trước hình/bảng (Table 1–3, Fig. 2–4; phụ lục S22, S43, S44, S50 kèm B_V là mốc tham chiếu). Bài trích v1.4-submission.

## 28. Vòng kiểm chứng thứ hai mươi mốt (2026-09-27)

Không chạy thêm thí nghiệm. Hai dòng thí nghiệm liều của Table 2: "Selection dose on training only; replicate-specific validation shared across doses" (không còn "validation fixed"). Cụm "fixed validation set" chỉ còn ở suy luận chính (Table 1), nơi đúng nghĩa. Lưu ý suy diễn giữ ở đoạn "In Table x, …" cạnh bảng theo quy tắc của tác giả. Bài trích v1.5-submission.

## 29. Rà soát trình bày: câu ngắn (2026-09-28)

Không chạy thêm thí nghiệm, không đổi số liệu (đã đối chiếu tập số trước/sau). Tách câu dài trong bài chính: độ dài trung bình 23,1 → 16,3 từ; câu trên 40 từ 33 → 0; chỉ còn 6 câu trên 30 từ, chủ yếu là định nghĩa có công thức. Giữ nguyên các qualifier đã chốt. Ký hiệu q in nghiêng ở tiêu đề và cột bảng; nhãn hình in nghiêng các biến. Bài trích v1.6-submission. Phụ lục chưa được tách câu (trung bình 20,9 từ).

## 30. Chỉnh văn phong bài chính (2026-09-28)

Không đổi số liệu, không đổi claim. Văn phong tự nhiên hơn: giảm nối "therefore" 14 → 6, "thus" 7 → 3, "It is" 13 → 6, bỏ "however" lặp; chuyển sang chủ động ở III-G; IV-A tách ba đoạn (nhãn chính; ba kiểm tra lấy lại; các họ learner và định nghĩa concept), IV-B tách ba đoạn (thiết kế; hiệu ứng chính; qua 0 và độ lớn). Giữ câu ngắn (trung bình khoảng 17 từ), Abstract 249 từ, mọi qualifier đã chốt.

## 31. Câu ngắn và văn phong cho phụ lục (2026-09-28)

Không đổi số liệu, không đổi claim (đã đối chiếu tập số trước/sau). Phụ lục: độ dài câu trung bình 20,9 → 17,4 từ; câu trên 40 từ 34 → 2, cả hai là định nghĩa hoặc công thức. Bớt "therefore" 13 → 8; bỏ các câu mở đầu bằng ký hiệu toán ("τ̂_k(1, −1) is…", và trong bài chính "ψ_k increases…").

## 32. Rà soát năm lượt: lặp, số liệu, ký hiệu, nói quá, trích dẫn (2026-09-28)

Không đổi số liệu, không đổi kết luận. Sửa:
- Lượt 1 (lặp): Conclusion và Discussion viết lại để không lặp nguyên văn Abstract/Introduction; bỏ "higher-resolution check".
- Lượt 2 (số liệu tĩnh trong phụ lục, đối chiếu JSON): R² asymmetry 0.33–0.37 → 0.33–0.36 (giá trị thật tối đa 0.3646). Đã kiểm AUROC 0.941/0.708/0.815/0.689 (vl3_learning.json, nay đưa vào Result/ và thêm dòng vào bảng tái lập), phase diagram (84%, −4.60…−0.23, +0.51…+2.85, +0.11), stress test (ψ −0.44, −0.65), Spearman 0.94/0.65, tương quan 0.97, 98.0%, độ phủ 11–69%.
- Lượt 3 (ký hiệu): s∗ thống nhất in nghiêng *s*∗, ψ_L(*s*), *s* = …; bỏ ký hiệu *Z* chưa định nghĩa, thay bằng *z*_k(*X*).
- Lượt 4 (nói quá/lặp): "at the training size" → "near the training size" ở Abstract và Introduction (320 so với khoảng 400 âm tính của M2); Discussion: phase diagram không đảo khi xác minh lành tính không phụ thuộc hình thái (b′ = 0), thay vì "phụ thuộc yếu" (b′ = 0.5 đã đảo 50%); rút gọn ghi chú Table 2 trùng văn bản.
- Lượt 5 (chú thích, trích dẫn): mọi bảng/hình chính và phụ lục đều được nhắc; tài liệu [1]–[44] trích theo thứ tự, 8 tài liệu phụ lục đều được trích; "Supplementary Sections S2 and S3"; check_split.py đọc được danh sách mục số nhiều.

## 33. Bỏ nhánh constrained learner; thu hẹp diễn đạt thiết kế dose (2026-09-28)

- Bỏ khỏi phụ lục toàn bộ nhánh "lesion-level sets and a constrained learner": đoạn lesion-level interval ở S1, tiểu mục S7, bảng và Fig. S4, dòng tái lập. Lý do: learner được ràng buộc bởi tập ước lượng (chứa xác suất thật ở 11–69% tổn thương), không có bảo đảm nối tập định danh với dấu của khái niệm; ổn định quyết định không nói gì về độ đúng với bệnh ẩn. Nhánh này là một đóng góp phương pháp khác, không thuộc chuỗi lập luận nhân quả của bài.
- Xóa khỏi repo: `vr3_icdl.py`, `vr3_icdl.json`, `figS4_icdl.png`, và hai script cũ không dùng (`vr7_figures.py`, `vr8_summary.py`); cập nhật `run_vr_pipeline.sh`, `vr11_paper_figures.py`, `build_docx.py`. Bảng tái lập nay là Table S51 (README cập nhật).
- Contribution 2: "mimics selective verification" → "a controlled, verification-like selection of training data. It does not intervene on clinical biopsy decisions."
- Không có thí nghiệm mới; số liệu bài chính không đổi.

## 34. Sửa theo phản biện review_25_3 (2026-11-26)

Phân tích hậu nghiệm, không đổi giao thức chính và không đổi nhãn của Bảng 1. Sửa:
- Hướng offset: chọn chỉ-đã-sinh-thiết cộng −log g vào logit Bayes; điều kiện đảo dấu Δ_M0(Δ_M0 − G_k) < 0.
- Prop 2: sàn tới hạn tính từ cận chính xác; exp(−Δ_q) chỉ là xấp xỉ diễn giải (phản ví dụ q = 0.01/0.02, s = 0.497).
  Cận trên đổi tên U → p̄. Khoảng marginal sharp là [q₁/p̄₀, p̄₁/q₀]; trùng [s·RR_Y, RR_Y/s] trên ISIC vì nhánh sàn hoạt động với s > 0.002.
- Hình 4 vẽ lại từ số đếm toàn cohort (vr47): đường có độ dốc +1, θ − δ = log OR_{D|S}; bản cũ dùng OR hiệu chỉnh và độ dốc −1 là sai.
- vr47: chuẩn hóa site cùng trọng số hai vế (ngưỡng color 0.63, size 0.59; loại site 3); kiểm toán Monte Carlo của vr30:
  nhãn image color khi lấy lại cả val (95% only) chỉ tái lập 57%, nên chưa phân giải.
- vr48: nhánh q + 1 − σ hoạt động ≤ 0.01% tertile thấp; σ̂ theo đúng input cho cùng sàn; isotonic tabular 37% ở cận 1e−6,
  sàn 0.40 / 0.28 / 0.20 với cận 1e−5 / 1e−6 / 1e−7.
- Lesion-skin contrast cũng giữ dấu điểm đối lập ở 7/7 định nghĩa, 4/4 họ: bỏ câu "color là concept duy nhất".
- Dose: "320 kỳ vọng" (thực tế 282–360); giảm đơn điệu của trung bình ở 6/6; đối chứng cùng cỡ đổi cả validation theo arm.
- S34 gọi đúng là log OR hiệu chỉnh của xác minh, không phải log B_V.

## 35. Sửa theo phản biện review_26_4 (2026-11-26)

Hậu nghiệm, không đổi nhãn Bảng 1. Sửa:
- 114 ca Indeterminate (75 melanocytic, 39 epidermal) đều S = 1, Y = 0. Giữ quy tắc nhị phân của bộ dữ liệu: D = ác tính theo quy tắc đó;
  ô S = 1, Y = 0 gọi là "biopsied recorded negatives". vr49: mã hóa loại khỏi xác minh hoặc coi là ác tính giữ mọi dấu; ngưỡng toàn cohort
  color 0.65/0.65/0.60, size 0.65, contrast 0.95/0.95/0.85.
- g_t = E[g(X̃) | t, Y = 0] chỉ khi t là hàm của X̃ hoặc S ⊥ t | X̃, Y = 0. 1.70 là log OR hiệu chỉnh gộp theo site, không phải log B_V.
- Prop 2: giả định khả tích nằm trong mệnh đề; s∗ = inf{s: ψ_L > 0}; lưới 0.01 là cận trên.
- vr47: với hỗn hợp sáu site cố định, color không đạt 95% (tối đa 1,728/2,000); size đạt ở 0.72.
- vr48 --iso-zero: các điểm isotonic ở cận 1e−6 gần như đều là 0 đúng của khớp.
- Bảng 2 cũ chuyển sang phụ lục; Bảng 3 thành Bảng 2. PDF A4 23 trang.

## 36. Sửa theo phản biện review_27_3 (2026-11-26)

Hậu nghiệm, không đổi nhãn Bảng 1. Sửa:
- M2 dừng sớm và hiệu chuẩn trên validation đã xác minh (lọc S = 1 trong vl_models.train); M0 trên toàn validation. Bài nay ghi đúng.
- Thang đầu ra: logit của xác suất đã clip [1e−7, 1 − 1e−7] (cap ±16.12), gọi là "raw". vr50: cap chỉ chạm M0 ảnh (11%,
  15% tertile dưới, 7% tertile trên color); logit trực tiếp giữ dấu cả 5 concept, |Δ_M0| tăng 0.05–0.13. Bootstrap không tính lại.
- Ngưỡng overlap (vr19) cố định theo tập train gốc, không tính lại trong bootstrap.
- vr49 dùng đúng trọng số bootstrap của vr35 (seed 35, cùng thứ tự); dòng cơ sở khớp tuyệt đối. Ngưỡng color và size = 0.65 ở cả ba mã hóa.
- 70/400 biopsied recorded negatives của M2 là ca bất định; ảnh hưởng lên Δ_M2 khi huấn luyện lại chưa kiểm tra.
- Kết luận về ψ chỉ ở mức "phân tích ISIC-2024 không thiết lập"; marginal gọi là "crude pooled", sáu site cố định không đạt tiêu chí.

## 37. Bootstrap trên logit trực tiếp và M2 không có ca bất định (2026-11-27)

Hậu nghiệm. vr51 dựng lại đúng 5,000 lượt × 3 seed của Bảng 1 (sai số tái lập ≤ 3e−6) và huấn luyện lại:
- Ảnh, logit trực tiếp: mọi nhãn Bonferroni giữ nguyên, tái lập 100%; Δ_M0 color [0.15, 3.43] (so với [0.26, 2.33]), size [0.55, 2.82].
- M2 không có 114 ca bất định (cả hai họ): mọi nhãn giữ nguyên; color–tabular vẫn chưa phân giải (0.71); gap 95% loại 0 ở 10/10 ô.
- Ước lượng điểm khi coi ca bất định là ác tính (huấn luyện lại M0 và M2): mọi dấu giữ nguyên.
Chạy bằng Code/supervise_vr51.sh (tách khỏi IDE, tự khởi động lại luồng khi GPU còn chỗ), 2026-11-26 22:10 → 2026-11-27 14:42.

## 38. Sửa theo phản biện review_28_3 (2026-11-27)

Không chạy thí nghiệm mới; đối chiếu kết quả đã lưu. Sửa:
- Ký hiệu Δ^Bayes cho tương phản logit Bayes chưa clip (Prop 1, điều kiện đảo dấu, dose tuyến tính, S1); Δ là thống kê thực nghiệm sau clip.
  Δ_q cho q thật, Δ̂_q cho ước lượng (Bảng 2). ψ dùng p chưa clip.
- Hai họ thứ cấp: checkpoint theo AUROC validation (mỗi 500 bước), validation M0 = toàn bộ dương + 10,000 âm lấy mẫu, logit trước
  sigmoid, đánh giá trên 30,000 tổn thương / 207 bệnh nhân (S11, chú thích Hình 2).
- Sai khác tái lập vr51 trên toàn bộ: ≤ 1.37e−5. Size–tabular: M2 đổi dấu ở 3/5,000 lượt khi loại ca bất định; nhãn và dấu điểm giữ nguyên.
- Half-sampling gọi là khoảng mô tả (thiếu hệ số lấy mẫu hữu hạn). Discussion marginal gắn với color/size, quần thể và cách chuẩn hóa.
- S8 và README: thêm lệnh --start -3 --end 0 và trỏ đúng bảng ánh xạ.

## 39. Sửa theo phản biện review_29_3 (2026-11-27)

Một kiểm tra mới, nhỏ (vr52, vài phút GPU); còn lại đối chiếu kết quả đã lưu. Không đổi giao thức hay số liệu chính.
- vr52_embed_provenance.py: tính lại embedding của 256 ảnh ISIC-2024 và 64 ảnh PAD-UFES-20 (rng 52) bằng V1 và V2.
  Embedding đã lưu khớp IMAGENET1K_V2 (cosine ≥ 0.999999, sai khác tối đa 0.0078 = làm tròn float16); V1 cho cosine trung vị
  0.08 / 0.13. Concept proxy khớp tuyệt đối.
- vl0_embed.py: ghim --weights IMAGENET1K_V2, ghi tên trọng số vào npz, dừng nếu tệp tái dùng có trọng số khác; mặc định
  --datasets isic2024,padufes (bỏ ISIC-2019, không dùng trong bài). S8 và README ghi lệnh --datasets isic2024 / padufes.
- §IV-F, S2, Bảng S7: kịch bản ψ = 0 ở sàn thật, 10/96 khoảng plug-in loại 0 (7 trên, 3 dưới), oracle 0/32; thêm cột oracle.
- Bảng 1 và S16: dòng thứ cấp ghi "outside the family"; S16 dùng khoảng 95% cho dòng thứ cấp (khớp Bảng 1).
- §III-F, S5: dừng sớm/hiệu chuẩn theo validation chỉ cho hai họ perceptron; hai họ thứ cấp chọn checkpoint theo AUROC.
- §IV-A, §VI, S6: lấy nửa mẫu là kiểm tra mô tả; image color và size Δ_M0 > 0 > Δ_M2 ở 300/300 mẫu con; bỏ khỏi §VI.
- build_docx.py: cập nhật mẫu ψ_k (dấu phẩy) và đồng nhất thức Δ^Bayes; Δ^Bayes nội dòng thành chỉ số trên; bản dựng dừng
  nếu thiếu công thức hiển thị. Đã kiểm tra: 3 phương trình OMML, mọi "Bayes" là superscript.

## 40. Sửa theo phản biện review_30_3 (2026-11-27)

Hậu nghiệm, không đổi giao thức. Hai kiểm tra mới, ngắn:
- vr53_semisynth_target.py: dựng lại ℓ, m, π₀ của vr34 (tái lập ψ và cận oracle đã lưu ≤ 1e−5; 0.008 ở gbm–image do GBM không
  bit-exact), tính ψ và cận oracle KHÔNG cắt ngưỡng. Cắt ngưỡng chỉ có tác dụng ở gbm–tabular (≤ 0.04% p < 1e−7): ψ dịch ≤ 0.0044,
  cận oracle ≤ 0.0089; không nhãn nào đổi. Mỗi kịch bản 96 bộ plug-in: ngược dấu 0; ψ = 0: 10 loại 0 (7 dương, 3 âm), oracle 0;
  ψ = −0.3: 11 loại 0 cùng phía, oracle chứa 0, ψ_U thấp hơn oracle 0.024–0.441; tipping floor plug-in thấp hơn oracle 9/96
  (mục tiêu dương; cao hơn 86, bằng 1) và 32/96 (mục tiêu 0). σ̂ không tách được khỏi q̂ (không lưu) → bỏ phát biểu "q alone".
  Bảng S7 dựng lại từ vr53. Thiết kế local: cắt ngưỡng không tác dụng.
- Bản sao sạch (git ls-files, TORCH_HOME trống, data chỉ ISIC-2024 + PAD-UFES-20): vl0_embed.py --datasets isic2024 tải V2, ghi
  weights, tái lập 401,059 vector đặc trưng và concept proxy y hệt (sai khác 0); --weights V1 trên tệp đó bị từ chối.
  Lưu ở vr52_embed_provenance.json["full_rebuild"]. Mọi tệp S8 có trong bản phát hành (trừ .npz ghi "not distributed").
- Rút gọn §IV-F (chi tiết hiệu chuẩn → S7) và §IV-G (công thức → S1; site, mã hóa ca bất định, B_V → S7). Abstract 249 từ.
- S28: định nghĩa "Replicates changing sign" (cặp trong cùng replicate, logit thô); size–image tại η = +1: −0.20 đến −0.02.
- Trích dẫn đổi sang v1.11-submission (chưa tạo tag). PDF qua soffice: 24 trang.

## 41. Sửa theo phản biện review_31_3 (2026-11-29)

Hậu nghiệm, không đổi giao thức hay số liệu chính. Kiểm tra mới, ngắn, trên dữ liệu và dự đoán sẵn có (vr54_scope_checks.py):
- dose: tỉ số xác suất chọn tertile trên/dưới của liều 320 tại η = 0,5 / 1: color 3,07 / 11,56; size 5,54 / 334 (cap);
  LSC 3,14 / 14,7. B_V huấn luyện 4,77 / 3,37 / 4,64 nằm giữa η = 0 và η = 1 cho cả ba concept.
- patient: test 209 bệnh nhân, trung vị 240 tổn thương (IQR 97–472, tối đa 2.859); 10 bệnh nhân nhiều nhất 23%. Tương phản
  trọng số theo bệnh nhân và bỏ từng bệnh nhân giữ dấu cả 12 ước lượng điểm chính.
- balance: trọng số vận chuyển của phân tích overlap cân bằng (SMD ≤ 0,11) ở 6/9 thiết lập của color; 3 thiết lập với σ̂ trên
  đặc trưng bảng (ngưỡng 5/10) không cân bằng (0,35–0,90; ESS 288–1.625). Tương phản "cân bằng theo bốn concept" mất cân bằng
  nặng (SMD 0,24 color, 1,45 size; ESS ~230–250) → không diễn giải; bỏ câu "removed the reversal of size".
- site: hỗn hợp sáu site cố định: color 1.728/2.000 lượt xác định, cả 1.728 đạt hai dấu ở sàn đủ cao → thất bại do 272 lượt
  không xác định; size 1.900/2.000 tại 0,72, chỉ 52% lượt Monte Carlo đạt ngưỡng.
- branch: Platt q̂, nhánh thứ hai ≤ 0,02% ở sàn 0,3–0,5, bằng 0 từ 0,6–1; ép σ̂ ≥ q̂, σ̂ khớp đầu vào, hay cận chỉ dùng q đều giữ
  sàn 0,38 / 0,49. ψ_L = Δ̂_q + log s − R₀(s), R₀ = 0,002 / 0,001; mọi sàn ở Bảng 2 cao hơn exp(−Δ̂_q) 0,003–0,011.
- Bản sao sạch: vr50_logit_clip.py từ embedding dựng lại tái lập 20 ước lượng điểm của Bảng 1 sai khác ≤ 6,7e−7.
Sửa bài: S = mô bệnh học liên kết trong đoàn hệ phát hành (K = 1), quy tắc chọn ảnh SLICE-3D (ưu tiên bệnh nhân, cửa sổ 3 tháng);
C_{E,k}, Δ (split thực) và Δ*(V) (thủ tục); Bonferroni "danh nghĩa"; dose = can thiệp quy tắc đưa âm vào ở cỡ kỳ vọng cố định;
đối chứng cùng cỡ = 80% M2, không phân rã M0–M2; đẳng thức chính xác s* ≥ exp(−Δ_q); thêm Chang 2022, Chang & Wiens 2024;
G → G_site, chỉ số site j; S1 điều kiện theo từng mệnh đề, nội suy; S3 lưới có trọng số; S25 cặp OLS/IV cùng mẫu; bảng mới
S18 (bệnh nhân), S37 (độ mạnh liều), S50 (cân bằng), S52 (PAD); Hình 1 nhãn Histopathology S, Site G_site. Trích dẫn v1.12-submission
(chưa tạo tag). Không chấp nhận chạy thêm lặp cho color–ảnh khi lấy lại validation: thu hẹp kết luận thay vì chạy.

## 42. Sửa theo phản biện review_32_3 (2026-11-29)

Hậu nghiệm, không đổi số liệu chính. Kiểm tra mới, ngắn (vr54_scope_checks.py):
- dose: tỉ số trọng số mũ chưa cap trên cùng pool; size 358 (η = 0,5) và 8,4 × 10⁹ (η = 1), cap kéo xuống 5,54 và 334, cap ràng
  buộc < 0,1% pool. Câu cũ "cap làm tăng tỉ số" sai chiều, đã sửa.
- proxy: Spearman proxy ảnh với TBP trên ISIC-2024: size −0,003 (loại), bốn proxy còn lại 0,42–0,68; PAD-UFES-20 1/2.298 ảnh lỗi mask.
- site: sàn nhỏ nhất để cả 1.728 lượt tính được thỏa hai dấu: 0,77.
Sửa toán: nội suy p_λ = expit((1 − λ)L + λH) (L, H đã ở thang logit); s* ≥ exp(−Δ_q) chỉ khi Δ_q > 0 và nhánh q/s hoạt động
khắp tertile dưới tại s₀ = exp(−Δ_q); phản ví dụ q₀ = 0,10, σ₀ = 0,99, q₁ = 0,20 cho s* = 0. Luật nguồn P (p, q, σ, g, s) tách
khỏi luật đánh giá E (a_{E,k}, trung bình tertile). Trên phân phối test thực nghiệm, mỗi ảnh có đầu vào riêng và một tertile nên
công thức strata là tập sharp cho đích mẫu test; outer set chỉ cho đích quần thể. Lemma 2 viết theo conditional logit + đúng dạng.
Khác: giả định D tại mốc chụp; luật bootstrap gộp (không phân tầng); 32 oracle / 96 plug-in, |ψ| < 0,008; Discussion thừa nhận
cận plug-in learner-scale dương ở một số sàn; ký hiệu ξ (seed), N = S(1 − Y), x̃; S49 là phân tích độ nhạy gán trọng số; IV-B đổi tiêu đề.

## 43. Sửa theo phản biện review_33_3 (2026-11-29)

Hậu nghiệm, không đổi số liệu chính. Kiểm tra mới (vr54 phần replicates, duplicates; dose thêm số tổn thương chạm cap):
- Trung bình T* (contrast ba seed sau một lần lấy lại) cùng dấu với ước lượng điểm ở cả 6 ô chính, cả M0 và M2, SE Monte Carlo ≤ 0,007.
  Tỉ lệ lần lặp giữ dấu: size–ảnh 1,000/1,000; color–ảnh 0,9994/1,000; color–bảng 0,9962/1,000.
- Không có vector đầu vào learner nào lặp lại trên test (cả hai họ), nên tertile là hàm của đầu vào dưới luật test thực nghiệm.
- Size η = 1: 213/320 âm tính kỳ vọng vào mẫu với xác suất 1 (η = 0,5: 46).
Sửa: bỏ đích Δ*(V); khoảng Bảng 1 là phân vị lấy lại của T* (nội suy tuyến tính), nhãn sign-separated = độ ổn định dấu khi refit,
có điều kiện trên split quan sát, không phải CI quần thể. Hai điều kiện riêng cho cận trên test (tertile là hàm đầu vào; giá trị
q, σ tại điểm test là đặc tả oracle; luật quần thể cần E được phủ bởi P). Chẩn đoán nhánh giới hạn ở color, Platt gốc, sàn 0,3–1.
Dose: size dương ở η = 0,5 (+0,21/+0,03), âm ở η = 1; dấu tại liều khớp B_V chưa quan sát. IV-D đổi tên; S49 "weighted";
ngưỡng ổn định = order statistic (inverted CDF, không nội suy); S59 giả định điểm trên input test; lệnh S29 đủ 1.000/3.000; ký hiệu φ, Δ̂.
Trích dẫn v1.14-submission (chưa tạo tag). PDF 26 trang.

## 44. Sửa theo phản biện review_34_3 (2026-11-29)

Không chạy thí nghiệm mới; chỉ đối chiếu kết quả đã lưu. Không đổi số liệu chính. Không làm kiểm tra dự báo 24 phép đo TBP (tùy chọn).
- Độ bền: size–ảnh tách dấu ở mức Bonferroni trên toàn tập test, validation cố định hoặc lấy lại; color mất tách dấu ở khoảng 95%
  có refit trên tập hạn chế theo σ̂, nhưng với learner cố định (chỉ lấy lại test) vẫn tách dấu ở 10/18 thiết lập (Bảng S47).
  Bỏ "common support", dùng "verification-propensity-restricted subsets" / "common restriction".
- G_k là hàm của luật quan sát trên miền g > 0; luật quần thể cần liên tục tuyệt đối; trên test cố định giá trị g là oracle, IV-C dùng ĝ.
- S6: hệ số logistic theo site là adjusted log OR, không xấp xỉ log B_V thô. S1: B_V còn là mốc so độ mạnh liều.
- Thuật ngữ khoảng: "[95% interval]" + quy ước ở S17; "Bonferroni-level quantile interval"; cột tái lập nhãn ghi tên nhãn;
  "primary descriptive comparison"; "rescaled half-sample interval at the Bonferroni quantile level".
- Ký hiệu: T^⋆, s_b^⋆, λ_G, chỉ số site h. Thêm Smith & VanderWeele (2019), kiểm tra qua Crossref (Epidemiology 30(4):509–516).
- Abstract 284 từ, tách cỡ cohort (401,059) khỏi tập test (78,625); bỏ câu phân tích sáu site khỏi Abstract.
- Hình: 7 hình nhúng đúng tệp và thứ tự trong hai bản Word. Tag v1.14 mở công khai (HTTP 200). Trích dẫn v1.15-submission (chưa tạo tag).

## 45. Sửa theo phản biện review_36_3 (2026-12-13)

Mọi phân tích dưới đây là hậu kiểm (post-inspection), chạy bằng `Code/vr55_checks.py` (supervisor `Code/supervise_vr55.sh`,
kết quả `Result/vr55_checks.json`, từng lần lặp trong `Result/vr55/`). Không đổi sáu so sánh chính, định nghĩa khái niệm hay họ learner.
- Đối chứng khớp cỡ, dùng chung validation: 20 lần lặp; mỗi lần dùng chung 178 tổn thương ác tính, một tập validation
  (74 ác tính, 111 âm tính ghi nhận, lấy ngẫu nhiên hoặc từ 139 tổn thương sinh thiết) và một seed; các nhánh chỉ khác nguồn
  âm tính huấn luyện. Color và size đổi dấu từ dương (ngẫu nhiên) sang âm (sinh thiết) ở 20/20 lần lặp, cả hai họ, cả hai nguồn
  validation; hiệu ứng ghép cặp trung bình −1,97 đến −0,68. Bản khóa (validation riêng từng nhánh) giữ nguyên.
- Ánh sáng chụp: learner cố định, 2.000 lần lấy lại bệnh nhân test; color khác dấu M0/M2 ở cả ảnh phân cực chéo và ánh sáng trắng
  (≥ 99,1% lần lấy lại). 99% ảnh ánh sáng trắng đến từ Site 5, nên phân tầng ánh sáng gần trùng phân tầng site.
- Phần đuôi hiếm sự kiện của q̂ (Platt, bảng, tertile dưới): 82% tổn thương có q̂ < 5×10⁻⁴, giữ 2,2/26,9 sự kiện kỳ vọng.
- Tỉ lệ isotonic ở cận dưới 10⁻⁶ là 42% (trước ghi 37% do sai số so sánh float32); sửa trong Bảng S nuis48 và Results.
- Bảng 2 với ba biến thể σ̂ (chung GBM, perceptron trên đầu vào riêng nâng lên q̂, bỏ nhánh thứ hai): sàn tipping trùng nhau
  ở cả 2.475 tổ hợp (3 fit gốc + 272 lần lặp ảnh × 3 khái niệm × 3 ước lượng q) và 27 tổ hợp fit gốc tabular.
  GBM trên đặc trưng ảnh không tái lập bit-exact (sàn điểm color 0,86 thay vì 0,84; sàn khác ở 239/825 tổ hợp);
  perceptron tái lập chính xác. Bảng 2 giữ lần chạy vr30 và báo cả hai.
- Cầu nối cùng lần lặp (dự báo dấu M2 = Δ_M0 hiệu chỉnh − G_k ước lượng bằng ĝ): 50 lần lặp đầu mỗi họ của vr22; dấu M2
  đúng ở 482/500 cặp (39–50/50 mỗi ô; yếu nhất size–tabular). Lần lặp 38–49 họ tabular chạy thêm một tiến trình song song
  rồi gộp theo chỉ số lần lặp (kết quả mỗi lần lặp chỉ phụ thuộc chỉ số).
- Ký hiệu: sàn trung bình tầng π₀¹ ≥ s_T (khác sàn điểm s_min của Mệnh đề 2).

## 46. Sửa theo phản biện review_37_3 (2026-12-13)

Mọi phân tích dưới đây là hậu kiểm (post-inspection), chỉ đọc đầu ra đã lưu, không huấn luyện lại: `Code/vr56_stored_checks.py`
→ `Result/vr56_stored_checks.json`. Không đổi sáu so sánh chính, định nghĩa khái niệm, họ learner hay quy tắc nhãn.
- Dự báo dấu M2 cùng lần lặp (50 lần lặp/họ của vr55): dấu M2 không đổi trong cả 50 lần lặp ở mọi ô, nên quy tắc dấu của −Ĝ_k
  khớp 500/500; quy tắc giữ dấu M0 khớp 111/500; quy tắc offset Δ̂_M0 − Ĝ_k khớp 482/500. Trong 389 cặp M0/M2 trái dấu, offset
  đúng 371; trong 111 cặp còn lại đúng 111. Cả 18 lần trượt là đảo dấu mà dự báo không vượt 0 (|dự báo| ≤ 0,28; 11 lần ở
  size–tabular). Kết luận: chỉ hướng của gap được hỗ trợ; độ lớn không cải thiện dự báo dấu M2. Bỏ tỷ lệ 96% khỏi Contributions và
  Conclusion.
- Bảng 2, ba biến thể σ̂ trong 3 fit gốc mỗi họ và 272 lần lặp ảnh: dấu ψ̂_L tại s = 0,8 và sự kiện đồng thời với Δ̂_M2 < 0 trùng
  nhau ở mọi tổ hợp; mọi đường cong lưu trữ đơn điệu tăng. Đường cong chênh tối đa 0,28 nhưng chỉ ở sàn < 0,2; từ 0,2 trở lên
  chênh ≤ 0,004. Sửa câu cũ "chênh tới 0,28 ở sàn cao" (sai vị trí) thành "ở sàn dưới 0,2".
- Đối chứng khớp cỡ dùng chung validation: hai nguồn validation dùng chung lần rút train, âm tính train của từng nhánh, ác tính
  validation và seed trong mỗi lần lặp (đã kiểm mã `run_matched`), nên chênh lệch giữa hai nguồn là ghép cặp. Hiệu ứng nguồn âm tính
  train nhỏ hơn về độ lớn khi validation âm tính là sinh thiết: color/size tabular 0,74 [0,59; 0,89] / 0,60 [0,47; 0,74];
  ảnh 0,16 [0,08; 0,25] / 0,28 [0,17; 0,39] (bootstrap 20 lần lặp). Ký hiệu τ_pool(v) theo nguồn validation v.
- Chẩn đoán đuôi: trung bình 1/q̂ (Platt, bảng) 88.645 ở tertile dưới và 38.078 ở tertile trên (đã có trong vr55, nay báo ở Bảng
  S62); không quy thành sai số chuẩn.
- Code availability trỏ tới release v1.18-submission (cần tạo tag khi commit).

## 47. Sửa theo phản biện review_38_3 (2026-12-13)

Hậu kiểm (post-inspection), chỉ đọc đầu ra đã lưu, không huấn luyện lại. `Code/vr56_stored_checks.py` được bổ sung trường,
chạy lại → `Result/vr56_stored_checks.json`; mọi trường cũ giữ nguyên giá trị. Không đổi so sánh chính, khái niệm, họ learner hay quy tắc nhãn.
- Bảng chéo đảo dấu M0→M2 (quan sát) × dự báo bởi Δ̂_M0 − Ĝ_k, 500 cặp: cả hai 371, chỉ quan sát 18, không cái nào 111,
  chỉ dự báo 0 (trường `bridge.*.rev_*`). So dấu chặt; |Δ̂_M0| nhỏ nhất 0,0009, |Δ̂_M2| 0,09, |dự báo| 0,011, nên không có giá trị 0.
  |dự báo| lớn nhất trong 18 lần trượt 0,278 (`bridge.total.miss_max_abs_pred_M2`).
- Ba biến thể σ̂ dùng chung q̂ trong mỗi fit/lần lặp. Điều đã kiểm là cùng chỉ báo "cận dưới dương" tại 0,8 (và sự kiện đồng thời),
  không phải cùng dấu ba mức; sửa cách viết ở mục 46. Số 2.475 tổ hợp chỉ thuộc đặc trưng ảnh; tabular có 27 tổ hợp riêng.
- Cột cuối Bảng S59 là giá trị lớn nhất qua ba seed; tối đa 0,0054 (không phải 0,005).
- Đối chứng khớp cỡ: chênh lệch giữa hai nguồn validation dùng giá trị chưa làm tròn (ví dụ 0,7359), nên có thể lệch 0,01
  so với hiệu các số đã làm tròn trong Bảng S28.
- Code availability trỏ tới release v1.19-submission (cần tạo tag khi commit).

## 48. Sửa theo phản biện review_39_3 (2026-12-13)

Hậu kiểm (post-inspection), khai báo là phân tích hậu nghiệm. Không đổi so sánh chính, khái niệm, họ learner, quy tắc nhãn hay
ngưỡng của bất kỳ phân tích đã khóa nào.
- `Code/vr57_g_support.py` (mới, chỉ CPU) → `Result/vr57_g_support.json`. Trên split gốc, seed 0–2, fit lại hai mô hình ĝ
  (perceptron "erm_verified" với nhãn S trong ca âm ghi nhận; gradient boosting max_depth 4, 400 vòng, lr 0,05) đúng như
  `vr22_pointwise_bridge.py` / `vr33_bridge_alt.py`; không fit lại M0, M2. Đại lượng vào log ĝ: xác suất thô cắt về
  [1e-7, 1 − 1e-7] trước logit, Platt trên ca âm ghi nhận của validation (nhãn S), log của xác suất đã hiệu chỉnh (luôn hữu hạn).
  Kết quả: không xác suất thô nào bằng 0 hay chạm cận trên; cận dưới chạm ở 0,9–5,3% tổn thương test với perceptron ảnh,
  0,001–0,022% với perceptron tabular, 0 với gradient boosting; theo tertile ngoài (perceptron ảnh) 0,8–8,1%, cao hơn ở tertile
  có trung bình log ĝ thấp hơn trong 14/15 tổ hợp seed × khái niệm. Đổi ngưỡng cắt sang 1e-9 hoặc 1e-5 (Platt fit lại) không đổi
  dấu Ĝ_k ở cả 60 tổ hợp; thay đổi lớn nhất 0,012 (1e-9) và 0,22 (1e-5).
- Không có đầu ra ĝ theo tổn thương cho các lần lặp bootstrap đã lưu; vr57 chỉ mô tả quy tắc plug-in trên split gốc và không
  chứng minh g > 0 tại các đầu vào test.
- Floor plug-in: so sánh trực tiếp đường ψ̂_L đã tính với exp(−Δ̂_q) (vr54: −0,0022/−0,0011 tại exp(−Δ̂_q), +0,0054/+0,0185 tại
  floor); bỏ giá trị R₀ khỏi phần thực nghiệm. Khoảng 0,003–0,011 nay ghép Δ̂_q và floor từ cùng một fit (`vr55_checks.py`, q̂
  lưu của các fit gốc); với năm hàng, Δ̂_q trùng `vr38_logit_tail.py` và floor trùng `vr30_q_bootstrap.py`. Hàng gradient
  boosting ảnh của Bảng 2 ghép floor 0,84 (vr30) với Δ̂_q 0,18 (vr38), hai lần chạy; lần chạy vr55 cho 0,16 và 0,86 từ một fit.
- Mô tả lại (không chạy mới): ridge của dự báo dose ảnh (một ridge mỗi lần lặp, penalty 10, ca âm ghi nhận của bệnh nhân train
  lấy lại có hoàn lại từ toàn bộ split train trước khi chọn theo η, tối đa 60.000 tổn thương, dùng chung cho năm mức dose; độ dốc
  dự báo = trung bình 20 lần lặp, là mẫu số của tỷ số và độ dốc đường nét đứt Fig. 3(a)); cột 1/q̂ của Bảng S62 (trung bình theo
  seed của 1/q̂ với q̂ cắt dưới 1e-7, rồi lấy trung bình ba seed).
- Bảng S21 bỏ cột phân vị 95 trùng với ngưỡng ổn định (cùng thống kê thứ tự thứ 950; có assert).
- Code availability trỏ tới release v1.20-submission (cần tạo tag khi commit).

## 49. Sửa theo phản biện review_40_3 (2026-12-13)

Không có lần chạy mô hình mới. Không đổi so sánh chính, khái niệm, họ learner, quy tắc nhãn hay ngưỡng của phân tích đã khóa.
- Bảng 2: mọi cột lấy từ một lần chạy `vr30_q_bootstrap.py` (`Result/vr30_q_bootstrap.json`, `Result/vr30/`). Δ̂_q nay đọc
  từ đường ψ̂_L lưu theo từng fit gốc (rep −3, −2, −1 = seed 0–2) tại s = 1, nơi p̄ = q̂ vì σ̂ < 1 (σ̂ chung lớn nhất 0,894);
  trung bình theo seed. Build assert: sai khác so với lần fit lại `vr38_logit_tail.py` < 1e-4 ở cả sáu hàng (lớn nhất 1,9e-5),
  và sàn tính lại từ cùng đường trùng cột sàn của vr30. Hàng gradient boosting ảnh: Δ̂_q = 0,18123 và sàn 0,84 từ cùng các fit.
  Mục 48 ghi hàng này "ghép hai lần chạy"; thực ra cả hai số đều có trong lần chạy vr30 — sửa lại ở đây. Khoảng cách sàn −
  exp(−Δ̂_q) ở sáu hàng: 0,0028; 0,0056; 0,0106; 0,0095; 0,0092; 0,0058 (giá trị đường lưu 4 chữ số, sai số trung bình ≤ 5e-5,
  không đổi phép làm tròn 0,003–0,011; có assert). Lần chạy `vr55_checks.py`: năm hàng trùng Δ̂_q (< 1e-4) và sàn; hàng
  gradient boosting ảnh cho 0,1553 và 0,86 (khoảng cách 0,0039, nằm trong khoảng trên).
- Định nghĩa đảo dấu: dấu khác 0 ngược nhau, Δ_M0·Δ_M2 < 0 và Δ_M2·ψ < 0. Đếm "cùng dấu" của Bảng 1 (vr43, sign(d0) == sign(d2)):
  build tính lại 100.000 tương phản ba seed từ `Result/vr19/`, `Result/vr39/`; không có giá trị nào bằng 0 (|giá trị| nhỏ nhất
  1,5e-5), số đếm trùng số có tích > 0 và trùng `vr43_three_seed_primary.json` ở mọi ô (assert). Bảng S33 ghi rõ tiêu chí
  Δ > 0 tại η = −1 và Δ < 0 tại η = 1 (đúng như `vr44_dose_estimand.py`).
- Dose: z_k là khái niệm chuẩn hoá đọc từ ảnh phát hành; quy tắc cho P(R = 1 | z_k, x̃, Y = 0) = ρ_η(z_k) nên
  r₀(x̃) = E[ρ_η(z_k) | x̃, Y = 0] không cần điều kiện trên X. Validation của dose: lấy mẫu theo lớp, dùng chung cho mọi mức dose.
- Code availability trỏ tới release v1.21-submission (cần tạo tag khi commit).

## 50. Sửa theo phản biện review_41_3 (2026-12-13)

Không có lần chạy mô hình mới; chỉ đọc đầu ra đã lưu. Không đổi phân tích đã khóa.
- Bảng 2 in exp(−Δ̂_q) ba chữ số (0,377; 0,274; 0,739; 0,481; 0,571; 0,834), nên khoảng 0,003–0,011 tính lại được từ số in
  (assert: khoảng tính từ số in trùng khoảng tính trước làm tròn). Bỏ chênh lệch 0,004 của lần fit lại vr55 khỏi bài chính;
  Δ̂_q của lần đó in ba chữ số (0,155) ở bài chính, S8 và chú thích S62.
- Hai lần fit lại được nêu tên và phạm vi: `vr38_logit_tail.py` chỉ fit lại q̂, khớp Δ̂_q < 1e-4 ở sáu hàng (Bảng S61);
  `vr55_checks.py` fit lại q̂ và tính sàn dưới ba phiên bản σ̂ (cùng q̂ trong một fit), khớp Δ̂_q và sàn ở năm hàng (Bảng S59, S62).
- Chú thích S59 và S62 (trước đây chỉ gán hàng gradient boosting ảnh cho vr55) nay ghi: mọi mục trừ cột vr30 lấy từ vr55.
  S62 trùng S61 (trung bình logit q̂ theo tertile < 1e-3, số sự kiện kỳ vọng < 0,05) trừ hàng gradient boosting ảnh (assert).
  Số tổn thương q̂ ≥ s đếm tại sàn của lần fit lại, trên 27.316 (color variegation) hoặc 26.841 (size) tổn thương tertile dưới.
- §IV-F: sự bất biến theo phiên bản σ̂ và số 9 / 0,0053 được gắn với lần fit lại vr55 (cùng q̂), không với q̂ của Bảng 2.
  Số 9 và phần đóng góp nay chỉ tính trên color variegation (khái niệm của Bảng 2): 0,0053; trước đây lấy max trên cả
  color và size (0,0054 thuộc hàng size của gradient boosting tabular). Bảng S59 vẫn liệt kê cả hai khái niệm.
- Code availability trỏ tới release v1.22-submission (cần tạo tag khi commit).

## 51. Sửa theo phản biện review_42_3 (2026-12-13)

Không có lần chạy mới; không đổi phân tích đã khóa hay số liệu.
- S7 ("Inputs, branches and clipping", điểm thứ hai): q ≤ σ chỉ suy từ Y ≤ S khi hai xác suất cùng điều kiện trên một đầu vào.
  σ̂ chung (gradient boosting trên `tabular_X`) và σ̂ input-matched cùng đầu vào với learner tabular; với learner ảnh chỉ
  σ̂ input-matched cùng đầu vào. Tỷ lệ Platt q̂ > σ̂ trên test (vr48, trung bình seed): tabular 12,7 / 13,6%, ảnh 7,2% là cặp
  cùng đầu vào (dấu hiệu hai ước lượng fit riêng không thỏa q ≤ σ); ảnh 38,0% với σ̂ chung có thể xảy ra cả ở quần thể.
  Câu sinh từ `vr48_nuisance_audit.json` (n_qsig48).
- S7 ("Why the estimates differ"): đại lượng lấy trung bình logit q là tương phản nguy cơ theo nhãn ghi nhận Δ_q, không phải
  đích bệnh ψ_k (định nghĩa bằng logit p).
- Code availability trỏ tới release v1.23-submission (cần tạo tag khi commit).

## 52. Sửa theo phản biện review_43_3 (2026-12-13)

Không fit lại mô hình nào; chỉ chạy lại bước tổng hợp của ba script trên các replicate đã lưu (sửa mã, khai báo hậu nghiệm).
- Kiểm tra tái lập từ bản clone ẩn danh của v1.23-submission: dựng lại độc lập Bảng 1 (10 hàng) và Bảng 2 (6 hàng) từ
  `vr19/`, `vr39/`, `vr30/`. Bảng 1 khớp mọi ô. Ở Bảng 2, khoảng Monte Carlo của hai hàng lệch 0,01 vì `summarize()` của
  vr30 đọc replicate theo thứ tự `glob` của hệ thống tệp rồi lấy lại mẫu theo vị trí. Cùng lỗi ở `vr29_bootstrap_audit.py`
  và `part_c()` của `vr47_counts_audit.py`. vr43, vr46, vr51, vr55, vr56 đã sắp theo khóa.
- Sửa: ba hàm trên sắp replicate theo số thứ tự trước khi lấy lại mẫu (seed Monte Carlo giữ nguyên: 5, 3, 470). Chạy lại
  `vr29_bootstrap_audit.py`, `vr30_q_bootstrap.py --summarize`, `vr47_counts_audit.py` (đủ main; phần a, b trùng từng trường).
  Chỉ các trường Monte Carlo đổi (vr29: 12 sai số chuẩn tabular; vr30: 20 trường tabular `*_mc_range`, `*_mc_undefined`;
  vr47: `allsplits_mc/tabular/color_variegation/reproduced` 0,987 → 0,986). Ước lượng điểm, khoảng, số đếm, ngưỡng không đổi.
  Số in thay đổi: khoảng Monte Carlo của ngưỡng ổn định, tabular perceptron Platt, [0,79; 0,85] → [0,80; 0,85] (Bảng 2 và
  §IV-F); Bảng S25 (kiểm tra một seed) sai số chuẩn Monte Carlo tabular color 0,032/0,059 → 0,031/0,057, size 0,034 → 0,033.
  Sau sửa, ba thứ tự tệp (gốc, tăng, giảm) cho cùng JSON (0 trường khác).
- S7: Y ≤ S với cùng đầu vào là điều kiện đủ cho q ≤ σ; với đầu vào khác, bất đẳng thức không nhất thiết đúng.
- §IV-C nhắc định nghĩa Ĝ_k (G_k của mục III-C với ĝ thay g). §III-A nói rõ mũi tên nét đứt của Fig. 1(a) là phép đọc
  tất định concept. S8 nêu thứ tự replicate trong lấy lại mẫu Monte Carlo.
- Code availability trỏ tới release v1.24-submission (cần tạo tag khi commit).

## 53. Rà lại review_43_3 trên v1.24-submission (2026-12-17)

Không có lần chạy mới; không đổi phân tích hay số liệu.
- Đối chiếu Fig. S1 (469 + 128 + 51 = 648 quần thể, một điểm bất đồng trên biên) và Fig. S2 (khớp Bảng S13) với văn bản.
- S5: bỏ câu "Fig. S2 plots them per seed", vì câu này đứng sau câu về CKA mà hình không vẽ CKA. Thêm câu: Bảng S13 và
  Fig. S2 chỉ gồm bốn concept có proxy ảnh được giữ; proxy size không theo size đo được (Spearman −0,003, §S6,
  `vr54_scope_checks.json`; loại theo Mục 4). Learner đặc trưng ảnh vẫn dùng size qua giá trị TBP.
- Code availability trỏ tới release v1.25-submission (cần tạo tag khi commit).

## 54. Sửa theo phản biện review_44_3 (2026-12-17)

Không có lần chạy mới; không đổi phân tích hay số liệu.
- §S5 (chẩn đoán biểu diễn, `vr4_finetune.py`, `vr5_representation.py`): đích ridge là số đo concept của hệ thống chụp
  toàn thân (`df[CONCEPTS[c]]`), không phải proxy ảnh. Readout chung, R² và hướng concept dùng mẫu đều 30.000 tổn thương
  test của Bảng S11 (`is_uniform`). Hướng layer-3 fit trên mẫu đó cộng các tổn thương test có tag thủ công; bước dịch là
  ±1 độ lệch chuẩn của hình chiếu activation (`step = std(A @ v)`), hiệu ứng là nửa hiệu hai logit, trung bình trên 3.000
  tổn thương của mẫu đều. Head swap đánh giá trên cùng 30.000 tổn thương (`vr13_headswap.py`).
- Câu R² sinh từ `vr5_representation.json` (n_r2_vr5): dải trên sáu fit của hai chế độ, và dải M0, M2 chồng nhau ở cả bốn
  concept (assert). Thay câu "Concept decodability was the same under both regimes".
- §V: "no evidence of a general representation-level reversal in the four concepts tested".
- Abstract viết lại một phần (281 từ): định nghĩa tương phản; 209 bệnh nhân test; số của hai đảo dấu ảnh (Bảng 1);
  kết quả chẩn đoán offset (≥ 97,5% lần lấy mẫu lại chung, mọi concept và họ, §IV-C); bỏ câu oracle (đã có ở §I, §III-E)
  và câu tổng kết cuối.
- Kiểm tra tái lập: Bảng S25 dựng lại độc lập từ `vr19/` của bản clone v1.25 khớp mọi ô.
- Code availability trỏ tới release v1.26-submission (cần tạo tag khi commit).

## 55. Abstract viết lại sát đề xuất B của review_44_3 (2026-12-17)

Không có lần chạy mới; không đổi số liệu. Theo yêu cầu của tác giả, Abstract theo cấu trúc và cách diễn đạt của bản B
(250 từ), với các sửa đổi:
- bỏ "only" (ô color/tabular đạt tiêu chí trên toàn bộ replicate nhưng chưa phân giải);
- "disease sign remained unresolved" → dấu phụ thuộc sàn giả định và mô hình nguy cơ nhãn ghi nhận (§IV-F);
- giữ câu thí nghiệm liều (§IV-B) và câu cận cho tương phản bệnh (Proposition 2);
- offset nêu điều kiện hỗ trợ "where that probability is positive" thay cho "on common support";
- thêm "all with opposite-sign point estimates" cho sáu so sánh chính (Bảng 1);
- "full pool" → "random" như trong bài; "%" → "percent"; "inconclusive" → "unresolved".
- Code availability trỏ tới release v1.27-submission (cần tạo tag khi commit).

## 56. Sửa theo phản biện review_45_3 (2026-12-17)

Một kiểm tra mới, hậu nghiệm, chỉ trên đầu ra đã lưu; không đổi phân tích chính hay số liệu đã báo cáo.
- Abstract (250 từ): hiệu tương phản Bayes-optimal "verified-only minus all-lesion" bằng tương phản tertile của offset
  −log g, nơi g > 0 (khớp §III-C); câu 97,5% nói rõ là ước lượng plug-in, so dấu với hiệu learner đã hiệu chỉnh, cho năm
  concept với đầu vào bảng và đặc trưng ảnh (hai họ chính, §IV-C); một câu nêu mọi so sánh được định sau khi xem dữ liệu;
  câu cuối nói về dấu của cận dưới plug-in, không phải dấu của ψ.
- §I, §IV-C, §V, §VI: số đếm 97,5% giới hạn ở hai họ chính và ghi là hậu nghiệm. Câu cuối §VI: quan hệ với bệnh phụ
  thuộc sàn và ước lượng rủi ro "trong phân tích plug-in".
- Nhãn dương ghi nhận: r₁ = 1 vì mọi tổn thương có Y = 1 đều đã xác minh (Y = D·S), không phải mọi ca ác tính. Các mẫu
  178/222 và 74 ca của validation trong đối chứng cỡ mẫu và thí nghiệm liều gọi là "recorded-positive"; 222/92/79 là số
  nhãn dương ghi nhận theo tập; 100/118 ở §IV-G là số nhãn dương ghi nhận của tertile dưới.
- §S5, đích "verified-lesion risk" của common readout: q̂ và σ̂ là hai mô hình gradient boosting riêng trên 47 cột đầu vào
  bảng (`vl1_identification.py`, `vl_nuisance.npz`), không dùng bệnh nhân test; tỷ số q̂/σ̂ được clip vào
  [10⁻⁶, 1 − 10⁻⁶] trước logit. Trên mẫu đều 30.000, q̂ ≥ σ̂ ở 2.908 tổn thương (đích ≈ 13,8), không tổn thương nào
  ở cận dưới. Kiểm tra hậu nghiệm `Code/vr58_readout_ratio.py` → `Result/vr58_readout_ratio.json`: tái tạo đúng các giá trị
  readout_S của `vr5_representation.json` (sai khác 0), rồi bỏ 2.908 tổn thương khỏi đích; mọi alignment giữ dấu ở mọi seed,
  M0 và M2 vẫn cùng dấu ở 3/3 seed cho cả bốn concept.
- §S5, phạm vi concept: Bảng S13 và Fig. S2 dùng danh sách IMAGE_CONCEPTS (`vr_common.py`) của các phân tích proxy ảnh ở
  §S6, vốn bỏ size vì proxy ảnh không theo số đo (Spearman −0,003). Các chẩn đoán dùng số đo, nên đây là lựa chọn phạm vi;
  trong các chẩn đoán biểu diễn chỉ head swap có size.
- `Code/vr5_representation.py` chỉ đọc seed 0–2 (`SEEDS`). Thư mục `Result/finetune/` có thêm seed 3, 4 (thêm sau cho head
  swap); không giới hạn thì chạy lại sẽ đổi Bảng S13. Chạy lại với giới hạn cho `vr5_representation.json` trùng từng byte.
  Log: `Log/run_vr5_vr58_r45.log`.
- Code availability trỏ tới release v1.28-submission (cần tạo tag khi commit).

## 57. Sửa theo phản biện review_46_3 (2026-12-18)

Không có lần chạy mới; không đổi phân tích hay số liệu.
- Abstract (250 từ): hướng phép trừ theo §III-C và Bảng S39, "all-lesion minus verified-only gap" bằng tương phản tertile của
  log g (g > 0); câu 97,5% dùng "the predicted gap … the calibrated gap"; câu thí nghiệm liều nói validation của mỗi lượt lặp
  dùng chung cho các liều. Câu mở đầu rút gọn để giữ 250 từ.
- §S5: dấu cosine chỉ nói về alignment trong chẩn đoán common readout, không cố định dấu của tương phản sau head; đáp ứng
  layer-3 đi qua layer 4 và head nên có thể khác chẩn đoán alignment (lesion-skin contrast, Bảng S13). Câu tóm tắt đầu §S5
  tách riêng ba chẩn đoán.
- §V: không khẳng định đảo dấu ở tầng biểu diễn; alignment giữ dấu cho bốn concept; head swap: |hiệu ứng head| >
  |hiệu ứng encoder| ở cả năm concept và mọi seed (tính lại từ `vr13_headswap.json`, khớp Bảng S14).
- Code availability trỏ tới release v1.29-submission (cần tạo tag khi commit).

## 58. Sửa theo phản biện review_47_3 (2026-12-18)

Không có lần chạy mới; không đổi phân tích hay số liệu.
- §III-C định nghĩa common class support: các đầu vào có 0 < q < 1 và g > 0, nơi cả hai chế độ thấy cả hai nhãn ghi nhận.
  Đẳng thức cho tương phản cần luật đánh giá nằm trên miền này và các trung bình tầng hữu hạn. Abstract ("on common
  class support with finite stratum means", 250 từ), §I và §VI dẫn về điều kiện này thay cho chỉ g > 0.
- §S7 (RR_D và ψ): p_P = p_E trên miền của E và P(D = 1 | x̃, t) = P(D = 1 | x̃) là điều kiện đủ ("holds if"), có thể
  nới thành đẳng thức trung bình trong từng tertile; thêm câu: trung bình nguy cơ trùng nhau vẫn cho phép tương phản
  trung bình logit và log tỷ số nguy cơ khác dấu.
- §V thêm kết quả layer-3 shift: đáp ứng đầu ra đổi dấu giữa hai chế độ ở một số concept; đi qua layer 4 và head nên
  đóng góp của biểu diễn chưa phân định (Bảng S13).
- Code availability trỏ tới release v1.30-submission (cần tạo tag khi commit).

## 59. Sửa theo phản biện review_48_3 (2026-12-18)

Không có lần chạy mới; không đổi phân tích hay số liệu.
- §III-G tách hai phép kiểm: các fit logistic quần thể trên 48 thiết kế log-linear kiểm dịch chuyển hệ số của Lemma 2
  (Bảng S3, `vr1_reversal_theory.py`); phase diagram trên 648 quần thể so đảo dấu của bộ học logistic verified-only tối
  ưu quần thể với vùng đảo dấu tertile của Lemma 1 (§S3, `vr2_phase_diagram.py`).
- §S2 mô tả thiết kế các dòng Lemma 2 của Bảng S3 (48 thiết kế mỗi dòng, hiệp biến tương quan 0 hoặc 0,5; dòng floor
  0,5 thay λ bằng đạo hàm trung bình của log(π¹/π⁰) trong nhóm ác tính nên sai số đo xấp xỉ này).
- §S3 nói rõ phase diagram không kiểm Lemma 2: log(π¹/π⁰) không tuyến tính theo c ở phần lớn lưới (kiểm số bằng lệnh
  tạm, không đưa vào bài: 630/648; chỉ 18 quần thể có a = b′ = γ = 0 là log-linear; bài chỉ ghi "most").
- §IV-A bỏ câu "The two concepts are robust along different axes"; nhãn tách lượng tử chỉ áp dụng cho tương phản
  tertile ngoài.
- Rút gọn: gộp câu mở đầu Bảng S3, câu kết §S3, câu ngưỡng theo site ở §S7 (0.63 và fixed mixture đã có ở Bảng S68).
- Code availability trỏ tới release v1.31-submission (cần tạo tag khi commit).

## 60. Sửa theo phản biện review_49_3 (2026-12-18)

Không có lần chạy mới; không đổi phân tích hay số liệu.
- Bảng S3, dòng "Phase diagram, population learner": tách hai số đếm lấy từ `vr2_phase_diagram.json` — 469 marginal
  association reversals (category = reversal, vùng của Lemma 1) và 470 learner coefficient reversals
  (M2_coef_reversed); agreement 647/648 (0.998). Build kiểm khớp với summary của JSON.
- §S3: quần thể bất đồng nằm gần biên δ = θ, phía attenuation; log OR_{D|S} = θ − δ = +0.05 trong khi hệ số M2 là
  −0.001 (sinh từ JSON, assert đúng một trường hợp, attenuation, β_M2 < 0 < θ − δ < θ).
- §S7, Hình S3: chú thích và đoạn dẫn nêu hai trục (π₀¹, γ), A_95 là A lớn nhất trên lưới đạt ngưỡng 95 percent của
  Bảng S70, và mỗi đường là tập (π₀¹, γ) với A(π₀¹, γ) = A_95 (đúng với `ax.contour(..., levels=[A_max95])` trong
  `vr41_marginal_site.py`). Miền A < A_95 là bên phải và bên dưới đường (A giảm theo π₀¹, tăng theo γ khi γ > 0).
- Code availability trỏ tới release v1.32-submission (cần tạo tag khi commit).

## 61. Bổ sung hậu nghiệm: cận bệnh cho đặc trưng ảnh và kiểm tra trên kết quả lưu trữ (2026-12-18)

Mọi phần dưới đây được thêm sau khi đã xem kết quả chính. Không đổi định nghĩa estimand, phân chia bệnh nhân, quy tắc
nhãn của Bảng 1 hay phân tích chính.
- `vr59_image_bounds.py` (tóm tắt ở `vr59_summary.py`, chạy bằng `supervise_vr59.sh`): cận trên của nguy cơ bệnh cho đặc
  trưng ảnh dùng min{q̂/s, 1} thay cho p̄ với σ̂ tính trên đặc trưng bảng. Lý do: Mệnh đề 2 cần q và σ trên cùng một đầu
  vào; σ̂ bảng không có điều kiện trên đặc trưng ảnh. Cận mới chỉ cần sàn và q, nên luôn hợp lệ và không hẹp hơn p̄.
  1.000 lần lặp, cùng cách rút bệnh nhân và seed với `vr30_q_bootstrap.py`; mọi bảng có cận ảnh đọc từ lần chạy này.
  PCA của gradient boosting tính với một luồng BLAS để lặp lại được.
- σ̂ bảng chỉ còn dùng cho cận của đặc trưng bảng và để định nghĩa các tập con test (§IV-D, hai sàn của §S7).
- `vr60_stored_checks.py` (không refit): tâm và khoảng phản xạ của bootstrap chính; hiệu ứng liều so với η = 0; mốc so sánh
  dấu bằng tỷ số tỷ lệ xác minh; phân rã B_V = tỷ số gắn thẻ × tỷ số liên kết; so head swap với mạng fine-tune cùng seed;
  số tập plug-in chứa ψ; số ca theo lớp và tertile.
- Phần half-sampling (`vr36_subsample.py`) chỉ báo khoảng 2,5 đến 97,5 phần trăm và tần suất dấu, không gắn nhãn tách.
- Hình 3(a) và Hình 4 chỉ đổi chú giải và vị trí nhãn, không đổi dữ liệu vẽ.
- Code availability trỏ tới release v1.33-submission (cần tạo tag khi commit).

## 62. Bổ sung hậu nghiệm: ngưỡng xuất ảnh 2,5 mm, sai số tổng hợp và thang đầu ra (viết trước khi chạy `vr61`, 2026-12-18)

Bối cảnh. Theo bài mô tả SLICE-3D, công cụ xuất ảnh giữ mọi tổn thương có thẻ bất kể kích thước, còn tổn thương phát hiện tự động
chỉ được xuất khi lớn hơn 2,5 mm. Số đếm trên bản phát hành (đã xem trước khi viết mục này): 4.563 tổn thương có
`clin_size_long_diam_mm` < 2,5, tất cả đều có thẻ; trong đó 204 có mô bệnh học và 101 ác tính. Các số đếm B_V và RR_Y khi bỏ nhóm
này cũng đã xem. Chưa xem bất kỳ kết quả learner nào trên quần thể này khi viết mục này.

Câu hỏi: đảo dấu M0–M2 có còn khi quy tắc xuất theo kích thước như nhau cho tổn thương có thẻ và không có thẻ?
- `vr61_export_rule.py`: giữ tổn thương có đường kính lớn nhất ≥ 2,5 mm ở train, validation và test. Điểm cắt tertile, chuẩn hóa,
  phân chia bệnh nhân và cấu hình learner giữ nguyên. Ba seed gốc cho ước lượng điểm; 1.000 lần lặp một seed lấy lại bệnh nhân
  của cả ba split, cùng bộ sinh số với `vr30_q_bootstrap.py`, cho mỗi họ. Đầu ra: Δ_M0, Δ_M2 thô của năm concept; khoảng cách đã
  hiệu chỉnh, Ĝ_k và log tỷ số đếm; đường cong ψ̂_L với min{q̂/s, 1} cho cả hai họ.
- Nhãn tách dấu dùng đúng hai mức của Bảng S21 (95% và 0,42–99,58%). Kết quả được báo cáo dù giữ hay mất đảo dấu. Nếu một concept
  mất dấu trái chiều ở ước lượng điểm, câu kết luận về concept đó phải giới hạn vào quần thể phát hành đầy đủ.
- Số đếm: B_V, tỷ số thẻ, tỷ số liên kết, RR_Y và log OR trong nhóm đã xác minh, có và không có nhóm dưới 2,5 mm.
- `vr60_stored_checks.py`: hàng tổng hợp của Bảng S42 dùng trung bình qua 200 lượt (trước là trung vị), cùng phép tính với các
  hàng concept; số lượt Ĝ_k gần hơn không đổi định nghĩa.
- `vr62_output_scale.py` (không refit): tương phản tertile tính bằng trung vị logit và bằng trung bình xác suất, từ logit test
  đã lưu của ba fit gốc, để xác định phạm vi theo thang của kết luận.
Mọi phần trên là hậu nghiệm, nằm ngoài họ sáu so sánh chính.
- Bảng S62 có thêm phép đếm trên cận hai nhánh cuối cùng của đặc trưng bảng (`tabular_cap` trong `vr60_stored_checks.py`, không refit).
- Ký hiệu: đích bệnh sau khi cắt xác suất viết là ψ_k^ε, ước lượng plug-in là ψ̂_L^ε; phần dư của khai triển đổi từ R₀, R₁ sang
  ζ₀, ζ₁; chỉ báo split huấn luyện đổi từ H sang H_tr.
- Code availability trỏ tới release v1.34-submission (cần tạo tag khi commit).

## 63. Bổ sung hậu nghiệm từ kết quả lưu trữ: đầu mút quyết định, mẫu huấn luyện M2, dự báo liều theo cặp (2026-12-19)

Không huấn luyện learner nào. Mọi phần dưới đây được thêm sau khi đã xem kết quả chính, kết quả `vr61` và kết quả liều `vr46`,
nên là phân tích mô tả hậu nghiệm. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính.
- `vr63_stored_checks.py`, phần `diameter`: số tổn thương dưới, đúng bằng và trên 2,5 mm, có và không có thẻ, và số giá trị thiếu.
  Quy tắc công bố là "larger than 2.5 mm"; bản phát hành có 3.418 tổn thương không thẻ đúng 2,50 mm, nên giữ điểm cắt ≥ 2,5 mm.
- Phần `support`: số tổn thương và số bệnh nhân huấn luyện M2 theo lớp và tertile, toàn bản phát hành và từ 2,5 mm trở lên.
- Phần `endpoints`: đầu mút 0,42% và 99,58% của Δ_M0 và Δ_M2 khi lấy lại cả ba split, một seed mỗi lượt (vr30/ và vr61/).
- Phần `dose_pairs`: với η = −1 → 0, 0 → 0,5 và 0 → 1, so hiệu ứng ghép cặp trên logit thô với hai dự báo của cùng quy tắc Poisson
  có trần, 320 mẫu âm kỳ vọng: offset (đúng với trần cho đặc trưng bảng; bậc một, bỏ qua trần cho đặc trưng ảnh) và log tỷ số xác
  suất vào mẫu trung bình giữa hai tertile. Báo cáo cả các ô mà tỷ số đếm gần hơn.
- Phần `refit_center`: khoảng cách từ điểm gốc tới trung vị refit, từ trung vị tới hai phân vị, dấu của từng learner. Khoảng hiệu chỉnh
  độ lệch (BC) được tính nhưng không gắn nhãn: với đặc trưng ảnh, đuôi trên chỉ còn dưới 0,2 lượt kỳ vọng trong 5.000.
- Bài chính rút gọn: Bảng 1 chỉ còn sáu so sánh chính kèm nhãn ở ba giao thức; hàng concept thứ cấp, hình bốn họ learner và hình mặt
  phẳng Lemma 1 chuyển sang phụ lục. Không đổi số liệu của chúng.
- Code availability trỏ tới release v1.35-submission (cần tạo tag khi commit).

## 64. Bổ sung hậu nghiệm từ kết quả lưu trữ: thứ tự lấy trung bình, ô cực đoan và phạm vi quần thể (2026-12-19)

Không huấn luyện learner nào. Mọi phần dưới đây được thêm sau khi đã xem kết quả ở mục 63, nên là phân tích mô tả hậu nghiệm.
Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính.
- `vr64_stored_checks.py`, phần `aggregation`: offset và tỷ số đếm của một liều khác nhau ở hai điểm, là thứ tự lấy log và lấy trung
  bình, và tập tổn thương được lấy trung bình (test so với kho âm tính huấn luyện). Tính cả bốn tổ hợp từ quy tắc đã biết, có trần,
  320 mẫu âm kỳ vọng, cho ba concept và ba cặp liều.
- Phần `closeness`: số ô mà offset gần hiệu ứng trung bình hơn, và sai số tuyệt đối trung bình khi bỏ ô kích thước 0 → 1. Báo cáo cả
  trường hợp tỷ số đếm gần hơn.
- Phần `same_fits`: khoảng cách M0 − M2 thô và sau hiệu chỉnh Platt của cùng ba fit gốc (vr19).
- Phần `lower_tertile`: tỷ lệ tổn thương dưới 2,5 mm và tỷ lệ dương tính ghi nhận trong mẫu huấn luyện M2 ở tertile thấp.
- Phần `diameter`: đường kính ghi nhận có hai chữ số thập phân; số tổn thương ở 2,50 và 2,51 mm.
- Bài chính nêu thêm kết quả đã có ở các Bảng phụ lục: độ loang màu đổi sang dấu âm ở M0 khi giới hạn test theo σ̂ trên đầu vào của
  chính learner; tỷ lệ chứa giá trị thật của tập plug-in; tổ hợp site cố định.
- Code availability trỏ tới release v1.36-submission (cần tạo tag khi commit).

## 65. Bổ sung hậu nghiệm từ kết quả lưu trữ: khoảng Jensen, ba giao thức quanh 2,5 mm và nguồn mẫu âm (2026-12-19)

Không huấn luyện learner nào. Mọi phần dưới đây được thêm sau khi đã xem kết quả ở mục 64, nên là phân tích mô tả hậu nghiệm.
Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính.
- `vr65_stored_checks.py`, phần `jensen`: J_t = log E[rho | t] - E[log rho | t] ở tertile dưới và trên, cho từng liều, trên test và trên
  kho âm tính huấn luyện. Hiệu J_1 - J_0 là chênh lệch giữa log tỷ số trung bình và tương phản của trung bình log.
- Phần `protocols`: thay đổi của sáu so sánh chính khi chỉ giới hạn test (learner gốc), rồi khi giới hạn cả train và validation và fit lại.
  Train và validation đổi cùng lúc, nên không tách riêng tác động của tập train.
- Phần `pools`: site, ánh sáng, đường kính và tertile của ba kho âm tính huấn luyện trong đối chứng cùng cỡ mẫu. Đây là thuộc tính đi kèm của
  nguồn mẫu âm, không phải yếu tố được thao tác riêng.
- Code availability trỏ tới release v1.37-submission (cần tạo tag khi commit).

## 66. Bổ sung hậu nghiệm: benchmark tỷ số đếm cho thí nghiệm đổi nguồn mẫu âm (2026-12-19)

Phần này được viết sau khi đã xem Bảng S33 (dự đoán offset và độ dịch quan sát của vr21) và đã tính tỷ số đếm từ số đếm cohort, nhưng
trước khi khớp ĝ đã hiệu chuẩn của phần `calibrated`. Là phân tích mô tả hậu nghiệm. Không khớp lại learner nào. Không đổi estimand,
phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính.
- `vr66_source_counts.py`, phần `cells`: với hai nhánh (gắn thẻ không có giải phẫu bệnh, biopsied), hai họ và năm concept, dự đoán đếm là
  -log[(n_{b,1}/N_1)/(n_{b,0}/N_0)] trên âm tính ghi nhận của tập huấn luyện. So với độ dịch trung bình đã hiệu chuẩn (vr21, 10 lượt) và với
  hiệu ứng ghép cặp trên logit thô của thiết kế dùng chung validation (vr55, 20 lượt). Ba concept chính là tóm tắt chính; năm concept báo kèm.
- Phần `calibrated`: vr21 dùng ĝ một seed, chưa hiệu chuẩn Platt, trong khi Ĝ_k ở Mục IV-C dùng ĝ đã hiệu chuẩn. Khớp lại ĝ của cả hai nhánh
  trên phân chia gốc, seed 0 đến 2, Platt trên âm tính ghi nhận của tập validation, rồi lấy trung bình ba seed. Đây là phân tích độ nhạy.
  Dự đoán gốc của vr21 vẫn là dự đoán chính của Bảng S33.
- Quy tắc đọc: chỉ nói một dự đoán "gần hơn" ở họ nào nếu điều đó đúng với cả hai cách khớp ĝ và cả hai thang đo. Nếu không, báo là
  không có ưu thế nhất quán.
- Code availability trỏ tới release v1.38-submission (cần tạo tag khi commit).

## 67. Bổ sung hậu nghiệm từ kết quả lưu trữ: thang cắt của mô phỏng bán tổng hợp và so sánh một seed cùng số lượt (2026-12-19)

Không khớp lại learner hay mô hình phụ nào. Viết sau khi đã xem kết quả ở mục 66, nên là phân tích mô tả hậu nghiệm. Không đổi estimand,
phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính.
- `vr67_stored_checks.py`, phần `semisynth`: các tập plug-in của vr34 có đầu mút đã cắt. Đếm lại tỷ lệ chứa đích và số tập loại trừ 0 với
  đích và tập oracle cùng cắt ở 1e-7 (đã lưu trong vr34), bên cạnh phép đếm với đích chưa cắt của vr53. Bài chính dùng phép đếm cùng thang.
- Phần `one_seed`: phân vị 0,42% của tương phản M0 trong hai bootstrap một seed. Bootstrap giữ cố định validation (5.000 lượt) được chia thành
  năm khối 1.000 lượt để so với bootstrap lấy lại cả ba tập (1.000 lượt) ở cùng số lượt.
- Hiệu ứng đổi nguồn mẫu âm: bài chính dẫn trước kết quả trên logit thô với validation dùng chung, theo từng nguồn validation, vì đó là
  hiệu ứng tau_pool(v). So sánh trên logit đã hiệu chuẩn (validation rút riêng theo nhánh) là đối chiếu bổ sung. Số liệu từng ô lấy từ
  `vr66_source_counts.json`.
- Phân tích tỷ số nguy cơ biên chuyển sang phụ lục S7. Không đổi số liệu.
- Code availability trỏ tới release v1.39-submission (cần tạo tag khi commit).

## 68. Bổ sung hậu nghiệm từ kết quả lưu trữ: hiệu giữa hai họ đầu vào (2026-12-19)

Không khớp lại learner hay mô hình phụ nào. Viết sau khi đã xem các bảng gốc của ba thiết kế, nên là phân tích mô tả hậu nghiệm. Không đổi
estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính.
- `vr68_family_contrast.py`: với từng ô, lấy hiệu ứng (hoặc gap) của đặc trưng bảng trừ của đặc trưng ảnh. Tỷ số đếm dùng chung cho hai họ nên
  dự đoán hiệu bằng 0; offset dự đoán một hiệu riêng theo đầu vào. Ba thiết kế: liều chọn mẫu (vr46, 9 ô), gap M0-M2 đã hiệu chuẩn (vr22,
  năm concept, 200 lượt), đổi nguồn mẫu âm (vr55, 6 ô ở mỗi nguồn validation).
- Ghép cặp: bộ sinh ngẫu nhiên của một lượt không phụ thuộc họ, và mọi lần rút xảy ra trước bước riêng của họ, nên hai họ dùng cùng tổn thương.
  Khoảng được lấy trên các hiệu ghép cặp. Ở thiết kế đổi nguồn, offset giữ cố định.
- Báo cáo cả ba thiết kế, kể cả kết quả bất lợi cho offset. Chín ô của thiết kế liều cùng một dấu và dùng chung lượt rút, nên đọc là một mẫu
  hình, không phải chín phép kiểm độc lập.
- Code availability trỏ tới release v1.40-submission (cần tạo tag khi commit).

## 69. Bổ sung hậu nghiệm từ kết quả lưu trữ: thang đầu ra của so sánh hai pipeline và tệp tóm tắt theo lượt (2026-12-19)

Không khớp lại learner hay mô hình phụ nào. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính. Viết sau khi đã xem
kết quả của Mục 68 trên logit thô.
- `vr68_family_contrast.py` nay gồm hai bước. `--replicates` gom mỗi lượt, so sánh, thang và concept thành một dòng trong
  `Result/vr68_family_replicates.csv` (1.600 dòng, không có dữ liệu mức tổn thương). Bước mặc định chỉ đọc tệp này và các JSON có trong kho.
  Mọi giá trị của Mục 68 giữ nguyên.
- Thêm thang đã hiệu chuẩn Platt cho thiết kế liều. Hiệu giữa hai pipeline: sai số trung bình của offset 0,31 so với 0,39 của dự đoán bằng 0,
  gần hơn ở 5/9 ô (logit thô: 0,19 so với 0,64, 7/9 ô). Khoảng bootstrap của hiệu hai sai số: [−0,18; 0,01] (thô: [−0,53; −0,34]). Lợi thế của
  offset về độ lớn vì vậy chỉ rõ trên logit thô. Thứ tự giữa hai pipeline giống nhau ở cả chín ô trên cả hai thang.
- So với tỷ số đếm trên thang đã hiệu chuẩn: offset gần hơn ở 9/9 ô ảnh và 5/9 ô bảng (thô: 8/9 và 4/9). Ở η = 1 của size, hệ số Platt âm ở
  17/20 lượt bảng và 12/20 lượt ảnh, nên đảo dấu tương phản đã hiệu chuẩn (đã ghi ở Mục 20).
- Cách đọc: đây là hiệu giữa hai pipeline đã khớp (khác đầu vào, độ rộng lớp ẩn và thang đầu ra), không phải hiệu ứng riêng của đầu vào.
- Đính chính về mốc thời gian: đối chứng khớp cỡ với validation riêng từng nhánh được thêm SAU khóa, cùng ngày (Mục 7), không phải do bản khóa
  cố định. Cụm "bản khóa" cho đối chứng này ở Mục 45 cần đọc theo nghĩa đó. Bài chính và phụ lục nay ghi đúng như vậy.
- Code availability trỏ tới release v1.41-submission (cần tạo tag khi commit).

## 70. Bổ sung hậu nghiệm từ kết quả lưu trữ: tập không có sàn, dấu của tương phản theo liều và nhãn ghi nhận theo lớp (2026-12-22)

Không khớp lại learner hay mô hình phụ nào. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính. Viết sau khi đã xem
mọi kết quả trước đó. Script: `Code/vr69_stored_checks.py`, đầu ra `Result/vr69_stored_checks.json`.
- Tập không có sàn. Từ *Y* = *D*·*S*, *q* ≤ *p* ≤ *q* + 1 − σ. Tính đầu mút plug-in đã cắt cho ba concept chính và ba ước lượng *q* của các
  lần khớp gốc. σ̂ bảng là ước lượng out-of-fold đã dùng; σ̂ ảnh là perceptron hiệu chuẩn Platt của `vr40` (không out-of-fold). Kết quả: mọi
  đầu mút dưới < −15, mọi đầu mút trên > 14; với color variegation, Platt: [−18,1; 16,9] (bảng) và [−15,5; 15,3] (ảnh). Không cấu hình nào
  định được dấu. Sàn vì vậy là điều kiện đủ, không cần; trong cohort này tập không sàn không có thông tin vì xác minh hiếm (0,27% tổn thương test).
- Một chiều. *p* = *q* thỏa mọi sàn nên ψ_L ≤ Δ_q ≤ ψ_U. Mọi Δ̂_q của Bảng 2 đều dương, nên các ước lượng này chỉ có thể ủng hộ dấu dương của
  tương phản bệnh, không bao giờ dấu âm.
- Dấu của tương phản theo liều. Cộng độ dịch dự đoán (Mục 63) vào tương phản trung bình quan sát ở η = 0 rồi so dấu với tương phản trung
  bình quan sát ở liều kia. Mỗi dự đoán đúng 16/18 ô. Có 9 lần đổi dấu quan sát: offset đoán 7, không đoán thừa; tỷ số đếm đoán 9 và 2 lần
  không xảy ra. Mốc η = 0 là giá trị quan sát, các ô dùng chung lượt khớp, nên đây là chẩn đoán trong cohort, không phải phép kiểm.
- Nhãn ghi nhận theo lớp. Log OR của *Y* giữa hai tam phân vị ngoài, trên toàn cohort, trong nhóm có tag và trong nhóm có mô bệnh học liên kết.
  Khoảng dùng lại đúng dòng số ngẫu nhiên của `vr35_marginal_rr.py` (2.000 lượt theo cụm bệnh nhân) nên lớp cuối trùng Bảng log OR đã công bố.
  Color variegation: +0,68 / −0,51 / −0,93; size: +0,68 / −0,03 / −0,60; lesion-skin contrast: +0,30 / −1,47 / −1,30.
- Bảng 1 thêm cột số lượt khớp có dấu trái nhau (đã lưu ở `vr60_stored_checks.json`) và khoảng của gap ở mức 0,42–99,58%. Không đổi nhãn nào.
- Các mức 0,42 và 99,58% được mô tả là mức phân vị mô tả; không có kiểm định và không kiểm soát tỷ lệ sai nào.
- Code availability trỏ tới release v1.43-submission (cần tạo tag khi commit).

## 71. Bổ sung hậu nghiệm từ kết quả lưu trữ: phần bị cắt của tập không có sàn, dấu M2 theo benchmark đếm, số lượt khớp sau mỗi ô liều (2026-12-23)

Không khớp lại learner hay mô hình phụ nào. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính. Viết sau khi đã xem
mọi kết quả trước đó. Script: `Code/vr70_stored_checks.py`, đầu ra `Result/vr70_stored_checks.json`.
- Sửa phát biểu ở Mục 70. Một sàn tự nó không đủ để định dấu. Dấu chỉ được định khi đầu mút oracle ở sàn đó loại trừ 0; nếu *q* hằng thì
  ngay cả *s*_min = 1 cũng cho ψ = 0. Sàn cũng không cần: nơi xác minh thường xuyên, tập không sàn đã có thể loại trừ 0. Tập không sàn được
  phát biểu bằng phân bổ khối lượng *p* = *q* + *u*, *u* ∈ [0, 1 − σ]; nơi *q* = 0 nó không phải giới hạn của tập có sàn.
- Ba ký hiệu sàn. *s*∗ là sàn lật oracle (từ *q*, σ thật); *ŝ*∗ là sàn lật plug-in trên lưới 0,01; *ŝ*₉₅ là ngưỡng ổn định bootstrap.
  Hai giá trị sau không chặn *s*∗. Không đổi con số nào của Bảng 2.
- Hệ quả hai cách đọc (lý thuyết, không có tính toán mới). Trên miền chung, *p* = *q* (mọi tổn thương ác tính đều được xác minh) và
  *p* = *q*/σ (xác minh độc lập với bệnh khi biết đầu vào) đều tương thích với luật quan sát. Tương phản bệnh bằng tương phản Bayes của M0
  ở cách đọc thứ nhất và của M2 ở cách đọc thứ hai. Nếu hai learner Bayes đảo dấu thì hồ sơ cho phép cả hai dấu. Mạng huấn luyện ở Bảng 1
  không xác lập tiền đề này.
- Hai giai đoạn (lý thuyết). *g* = *g*_tag·*g*_link, nên *G*_k là tổng hai tương phản. Không huấn luyện learner chỉ dùng tổn thương có tag.
- Phần bị cắt của tập không sàn. Cận trên tính theo thứ tự min{1, *q̂* + 1 − σ̂} rồi cắt về [10⁻⁷, 1 − 10⁻⁷]; script khẳng định kết quả
  trùng với `vr69` và với cách nâng σ̂ lên max{*q̂*, σ̂}. Color variegation, Platt: cận ≥ 0,99 ở 98,6% (bảng) và 98,7% (ảnh) tổn thương tam
  phân vị dưới; chạm mức cắt trên ở 18,5% và 7,4%; trên 18 cấu hình là 7,2–81,0% (cao nhất với gradient boosting). Độ rộng vì vậy chủ yếu
  đến từ xác minh hiếm và biến cố hiếm, không phải từ mức cắt. Đây là kết quả plug-in; nó không chứng minh tập oracle chứa 0.
- Dấu M2 trong cùng lượt lặp. Trên 50 lượt mỗi họ của `vr55` (500 cặp concept–lượt), tính lại log *B*_V từ đúng mẫu huấn luyện của từng
  lượt. Offset đúng dấu 482/500 và bỏ sót 18 lần đảo dấu; benchmark đếm đúng 496/500 và bỏ sót 4. Không bên nào đoán thừa. Với so sánh quan
  sát, offset vì vậy không cho dấu tốt hơn benchmark đếm; lợi thế của nó, nếu có, chỉ ở độ lớn.
- Số lượt khớp sau mỗi ô liều (18 ô, 320 mẫu âm kỳ vọng). Thêm khoảng 95% của trung bình (10.000 lượt lấy lại 20 lượt lặp, seed 70) và số
  lượt khớp âm. Ba ô ở η = 0,5 có khoảng chứa 0 và 10/20 lượt âm (color variegation ở cả hai đầu vào, size với đặc trưng ảnh): dấu chưa xác
  định. Trong 15 ô còn lại mỗi dự đoán đúng 14. Offset sai ở size, η = 1, ảnh (20/20 lượt âm); benchmark đếm sai ở size, η = 0,5, bảng (4/20).
- Liên hệ biên. In 1/RR_Y với ba chữ số: 0,509 (toàn cohort) và 0,101 (≥ 2,5 mm, từ RR_Y = 9,8526). Hai ngưỡng tái lấy mẫu 0,65 và 0,20
  mô tả thủ tục lấy lại mẫu, không có độ phủ. Dấu của RR_D − 1 không định dấu ψ.
- Tên gọi: "Primary refit-stability analysis" thay cho "Primary inference". Không đổi phân tích.
- Code availability trỏ tới release v1.44-submission (cần tạo tag khi commit).

## 72. Bổ sung hậu nghiệm từ kết quả lưu trữ: khoảng cách M0–M2 trên hai thang đầu ra, tập không sàn có chặn 0,99, kiểm tra ước lượng offset có trần (2026-12-23)

Không khớp lại learner nào. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính. Viết sau khi đã xem mọi kết quả
trước đó. Script: `Code/vr71_stored_checks.py` (đầu ra `Result/vr71_stored_checks.json`) và `Code/vr71_offset_cap_check.py` (đầu ra
`Result/vr71_offset_cap_check.json`).
- Sửa phát biểu ở Mục 71. Không quy độ rộng của tập không sàn cho xác minh hiếm, biến cố hiếm hay mức cắt. Nâng σ̂ lên max{*q̂*, σ̂} và
  chặn cận ở 1 là cùng một phép toán, nên không phải một kiểm tra độc lập.
- Thang đầu ra của khoảng cách quan sát. Trên 50 lượt đầu mỗi họ (các lượt `vr55` chạy lại với cùng seed của `vr22`), so Ĝ_k và log *B*_V
  với khoảng cách M0–M2 trên logit thô và logit sau Platt của cùng các lượt khớp. Đặc trưng ảnh: sai số tuyệt đối trung bình 0,83 so với
  0,51 trên logit thô (offset gần hơn ở 35/250 cặp) và 0,20 so với 0,53 sau Platt (245/250). Đặc trưng bảng: 0,49 so với 0,44 và 0,48 so
  với 0,44. Hệ số Platt trung vị của M0, M2, ĝ: 0,39; 0,54; 0,38 (ảnh) và 0,93; 1,02; 0,76 (bảng). Vì M0 và M2 được hiệu chỉnh riêng,
  khoảng cách sau hiệu chỉnh bằng *a*₂ lần khoảng cách thô cộng (*a*₀ − *a*₂) lần tương phản thô của M0. Kết luận: với đặc trưng ảnh,
  offset chỉ gần hơn sau hiệu chỉnh; không thang nào là logit Bayes không cắt của Mệnh đề 1, nên các sai số này không kiểm định đồng nhất
  thức. Mọi câu "hệ số góc bằng một" chỉ gắn với khoảng cách Bayes trên log *g*.
- Dấu M2 trong cùng lượt lặp. Dấu M2 (sau hiệu chỉnh) không đổi trong bất kỳ ô concept–họ nào qua 50 lượt. Riêng −Ĝ_k và riêng −log *B*_V
  đều khớp dấu M2 ở 500/500 cặp. Các con số 482/500 và 496/500 của Mục 71 vì vậy đo số lần phép dịch từ tương phản M0 quan sát vượt qua 0
  trong cohort này, không phải khả năng dự đoán đảo dấu ở dữ liệu mới.
- Tập không sàn có chặn. Thay cận trên bằng max{*q̂*, min{*q̂* + 1 − σ̂, 0,99}}, cùng ε. Cả 18 cấu hình vẫn chứa 0; đầu mút dưới từ −14,7
  đến −11,4, đầu mút trên từ 11,6 đến 15,4. Color variegation, Platt: [−13,0; 13,9] (bảng) và [−11,9; 12,6] (ảnh). Tổn thương chạm mức cắt
  trên mà *q̂* ≤ σ̂ chiếm nhiều nhất 0,02% một tam phân vị; phần còn lại có *q̂* > σ̂. Đây là kết quả plug-in cho mục tiêu đã cắt.
- Kiểm tra phương pháp cho ước lượng offset có trần. Trên đầu vào bảng, nơi *r*₀ = ρ_η(*z*_k) đã biết, khớp logit phân số (ridge chọn theo
  quasi-deviance trên mẫu âm validation; 241.263 mẫu âm huấn luyện, 80.857 mẫu âm validation, 47 đặc trưng; không dùng learner nào của bài).
  Bảy ô có nhiều nhất một tổn thương chạm trần: lệch tối đa 0,00425 (bài ghi "within 0.005"). Size ở η = 0,5 và η = 1 (46 và 213 trong 320 mẫu âm kỳ vọng chạm trần):
  0,59 so với 0,69 và 0,80 so với 1,38. Ước lượng thất bại đúng ở nơi trần có hiệu lực, nên không chạy cho đặc trưng ảnh. Mọi phát biểu về
  offset ảnh của liều là dự đoán bậc nhất.
- Lý thuyết, không có tính toán mới. (i) Độ rộng của tập định danh không sàn ít nhất bằng |Δ^Bayes_M0 − Δ^Bayes_M2| = |*G*_k| (thang không
  cắt; Ĝ_k và khoảng cách giữa hai mạng không cho cận bảo đảm). (ii) Định nghĩa đảo dấu so với bệnh viết đối xứng cho *m* ∈ {M0, M2}; trên
  thang Bayes, M2 đảo khi ψ(ψ + Λ) < 0 và M0 khi ψ(ψ + Λ + *G*) < 0, với Λ là tương phản của log(π¹/π⁰). (iii) "Chính xác" của dự đoán liều
  dạng bảng là độ dịch Bayes khi luật cố định (κ_η lấy từ mẫu âm huấn luyện) áp lên một luật nguồn có miền chung.
- Liên hệ biên. Viết RR_D = RR_Y/*A*: RR_D > 1 khi và chỉ khi *A* < RR_Y; tỷ lệ xác minh trên 1/RR_Y ước lượng (khoảng 0,509 và 0,101) là
  điều kiện đủ. 0,65 và 0,20 là mốc ổn định tái lấy mẫu, không có độ phủ.
- Hình 2(b): nhãn trục tung đổi thành "Observed gap, calibrated logit" (`Code/vr11_paper_figures.py`); dữ liệu của hình không đổi.
- Code availability trỏ tới release v1.45-submission (cần tạo tag khi commit).

## 73. Bổ sung hậu nghiệm từ kết quả lưu trữ: sàn suy ra từ hồ sơ, rủi ro khớp trên 0,99, và làm rõ phạm vi ba phát biểu (2026-12-23)

Không khớp lại learner nào. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu so sánh chính. Viết sau khi đã xem mọi kết quả
trước đó. Script: `Code/vr72_stored_checks.py` (đầu ra `Result/vr72_stored_checks.json`; đọc các mảng theo tổn thương của `vr70`, không
phân phối).
- Sàn suy ra từ hồ sơ. Từ *p* ≤ *q* + 1 − σ suy ra *s* = *q*/*p* ≥ *q*/(*q* + 1 − σ) khi *q* > 0; cận này chặt và chỉ cần *Y* = *D*·*S*.
  Giá trị plug-in *q̂*/min{1, *q̂* + 1 − σ̂} tại tổn thương kiểm thử, 18 cấu hình (ba concept, ba ước lượng *q*, hai đầu vào). Color
  variegation, Platt, tam phân vị dưới: dưới 0,01 ở 98,6% (bảng; trung vị 0,00008) và 99,0% (ảnh; trung vị 0,00030). Trên 18 cấu hình:
  dưới 0,01 ở 98,2% đến 99,8%; đạt sàn tới hạn plug-in của cùng cấu hình ở nhiều nhất 0,03%. Kết luận: hồ sơ không xác nhận sàn nào của
  Bảng 2, và cũng không bác bỏ sàn nào.
- Rủi ro khớp trên 0,99. Cận có chặn max{*q̂*, min{*q̂* + 1 − σ̂, 0,99}} giữ nguyên *q̂* ở nơi *q̂* > 0,99. Không tổn thương nào của hai
  tam phân vị ngoài có *q̂* như vậy với hai ước lượng perceptron; với gradient boosting nhiều nhất ba tổn thương mỗi tam phân vị (6 trong
  18 cấu hình). Câu "không cần rủi ro trên 0,99" được viết lại kèm ngoại lệ này.
- Hai cách đọc và quy mô. Nếu mọi tổn thương ác tính đều được xác minh: tỷ lệ bệnh 393/401.059 = 0,098%. 393/1.068 = 36,8% chỉ mô tả các
  tổn thương đã xác minh. Không ước lượng E[*q*/σ] vì hai nuisance khớp riêng vi phạm *q* ≤ σ ở nhiều tổn thương. Tỷ số theo đầu vào
  π¹/π⁰ = (*s* − *q*)/(σ − *q*) ≥ *s*_min/σ khi *s*_min ≥ σ; không gắn con số cho tỷ số này.
- Hướng của tập có sàn: tách hai phát biểu. Mức oracle: *p* = *q* thỏa mọi sàn, nên khi Δ_q > 0 không sàn nào định danh ψ_k âm. Mức
  plug-in: mọi Δ̂_q của Bảng 2 dương, nên với các lượt khớp này tập ước lượng chỉ có thể loại 0 về phía dương. Đây là tính chất của thủ
  tục; đầu mút ước lượng dương không xác lập dấu của ψ_k^ε, và Bảng 2 không cho biết learner nào thuận với bệnh. Thêm sàn điểm của đầu ra
  chưa hiệu chỉnh từ `vr30`/`vr59`: 0,37 (bảng) và 0,17 (ảnh), so với 0,38 và 0,49 sau Platt.
- Tái trọng số theo σ̂ (số liệu đã có ở `vr40_support_composition.json`, không tính mới). Câu "không khôi phục dấu dương" chỉ áp dụng cho
  bốn ô σ̂ trên chính đầu vào của learner (bách phân vị 5 và 10, hai họ). Trên cả 18 thiết lập σ̂ × ngưỡng, tái trọng số đổi dấu điểm M0 ở
  bốn thiết lập, đều với σ̂ khớp trên đặc trưng bảng, một số còn mất cân bằng lớn. "σ̂ trên đầu vào kia" nói về tương phản chưa tái trọng số.
- Hai loại sai của Bảng dấu theo liều (số liệu đã có ở `vr69_stored_checks.json`). Offset: dự đoán 7/9 lần đổi dấu quan sát, 0 lần đổi dấu
  không xảy ra. Benchmark đếm: 9/9 và 2 lần không xảy ra. Bỏ câu "mọi lợi thế của offset nằm ở độ lớn". Tách kết quả neo ở liều trung tính
  (18 ô) khỏi phép dịch từ M0 quan sát trên logit đã hiệu chỉnh (482 và 496 trên 500 cặp).
- Nguồn validation điều biến τ_pool(*v*) (số liệu đã có ở `vr56_stored_checks.json`). Với mẫu âm validation sinh thiết, hiệu ứng nhỏ hơn
  về độ lớn: 0,74 [0,59; 0,89] (color variegation) và 0,60 [0,47; 0,74] (size) với đặc trưng bảng; 0,16 và 0,28 với đặc trưng ảnh. Mỗi
  nhánh có 178 dương và 320 âm, gần với thành phần lớp của M2 (222 và 400), không phải bằng đúng. Lesion-skin contrast, nhánh ngẫu nhiên
  dương ở 15 đến 20 trên 20 lượt với validation chung, 12 và 18 với validation rút riêng từng nhánh.
- Trình bày. Ví dụ PAD-UFES-20 thành một đoạn của Mục IV-D; mục kết quả cuối là IV-E. Cột số lượt đồng thời (ψ̂_L^ε > 0 và Δ̂_M2 < 0 ở sàn
  0,8) rời Bảng 2, vẫn nằm ở Bảng phụ lục về số lượt đồng thời. Thêm dòng Δ^Bayes_M2 = ψ + Λ và đoạn điều kiện theo từng kết quả ở III-E.
- Code availability trỏ tới release v1.46-submission (cần tạo tag khi commit).

## 74. Bổ sung hậu nghiệm từ kết quả lưu trữ: tách 15 cấu hình cùng đầu vào khỏi 3 cấu hình PCA-64, cận oracle và chẩn đoán từ hàm đã khớp, cùng thang logit trong tiêu chí đảo dấu (2026-12-23)

Không khớp lại learner nào. Không có script mới và không có tệp kết quả mới. Không đổi estimand, phân chia bệnh nhân, quy tắc nhãn hay sáu
so sánh chính. Viết sau khi đã xem mọi kết quả trước đó. Mọi con số mới là tóm tắt lại các tệp đã lưu (`vr69_stored_checks.json`,
`vr70_stored_checks.json`, `vr71_stored_checks.json`, `vr72_stored_checks.json`).
- Hàng PCA-64. Với đặc trưng ảnh, gradient boosting chỉ thấy *Z* = 64 thành phần chính của đầu vào. Ước lượng đó nhắm *q*_Z = P(*Y* = 1 | *Z*),
  bằng *q* chỉ khi P(*Y* = 1 | *X̃*) là hàm của *Z*. σ̂ của các hàng ảnh dùng toàn bộ đầu vào ảnh, nên *q*_Z ≤ σ không bắt buộc đúng ngay cả
  với hàm thật (ví dụ hai đầu vào cùng *Z*, (*q*, σ) = (0,18; 0,20) và (0,02; 0,03): *q*_Z = 0,10 > 0,03). 18 cấu hình không sàn được tách
  thành 15 cấu hình ghép *q̂* và σ̂ trên một đầu vào (9 bảng, 6 ảnh với perceptron) và 3 cấu hình trộn đầu vào (ảnh, gradient boosting).
- Tóm tắt lại theo hai nhóm. Mười lăm: Δ̂_q từ 0,17 đến 1,29; mọi đầu mút dưới < −15 và trên > 14; cận trên của rủi ro ≥ 0,99 ở 98,2% đến
  98,7% tổn thương tam phân vị dưới; chạm mức cắt trên ở 7,2% đến 81,0%; tập có chặn 0,99 nằm trong [−14,7; −11,4] và [11,6; 15,4]; cả 15
  tập chứa 0, có chặn hay không. Ba: Δ̂_q từ 0,05 đến 0,19; cận ≥ 0,99 ở 96,5% đến 97,1%; *q̂* > σ̂ ở 42,0% đến 46,4% (không phải bằng chứng
  hai nuisance mâu thuẫn); cả ba tập chứa 0. Ba cấu hình này chỉ là kiểm tra mô tả với hai mức thông tin.
- Cận oracle và chẩn đoán. Luật quan sát cho *s* ≥ *q*/(*q* + 1 − σ) khi *q* > 0. Một sàn chỉ suy ra được nếu cận này đạt sàn hầu khắp nơi
  trên {*q* > 0} theo luật đánh giá. *q* = 0, σ < 1: cho phép bệnh ở tổn thương chưa xác minh với *s* = 0. *q* = 0, σ = 1: rủi ro bằng 0, sàn
  rỗng. Không luật quan sát nào bác bỏ một sàn vì *p* = *q* thỏa mọi sàn. Giá trị *q̂*/min{1, *q̂* + 1 − σ̂} chỉ là chẩn đoán từ hàm đã khớp:
  dưới 0,01 ở 98,2% đến 99,6% (15 cấu hình) và 99,6% đến 99,8% (3 cấu hình). Câu kết: chẩn đoán này không kiểm chứng sàn nào của Bảng 2;
  bỏ cách viết "hồ sơ không xác nhận sàn nào".
- Cùng thang logit. Learner đã khớp: đảo dấu so với bệnh là Δ_{m,k}·ψ_k^ε < 0 (cả hai trên logit đã cắt). Learner Bayes chưa cắt:
  Δ^Bayes_{m,k}·ψ_k < 0. Sàn trên *s*∗ cho ψ_k > 0 trên logit chưa cắt; với learner đã khớp cần đầu mút dưới dương của tập cho ψ_k^ε và
  Δ_{M2,k} < 0 trên cùng đầu vào, luật đánh giá và điểm cắt. Bảng 2 là giá trị plug-in cho ψ_k^ε, không chặn *s*∗.
- Độ rộng và hai cách đọc. Tập định danh không sàn rộng ít nhất bằng |*G*_k|, tức khoảng cách tuyệt đối giữa hai tương phản Bayes chưa cắt.
  Cách đọc thứ nhất: 393/401.059 = 0,098%. Cách đọc thứ hai: E_P[*q*/σ] khi σ > 0 hầu khắp nơi; nếu P(σ = 0) > 0 thì cộng phần chưa biết
  trong [0, P(σ = 0)]. *q*/σ = P(*Y* = 1 | *x̃*, *S* = 1) là đích Bayes của M2, nên không cần tỷ số hai nuisance. Vẫn không báo giá trị này:
  hiệu chỉnh trên tổn thương đã xác minh không cho biết độ chính xác ở đầu vào hiếm khi được xác minh. 36,8% không đo chênh lệch hai cách đọc.
- Trình bày. Mục IV-D đổi tên thành "Restricted populations"; đoạn PAD-UFES-20 mang nhãn "descriptive comparison" và tách hai phép so sánh
  (liên hệ với nhãn ghi nhận; đầu ra của learner). Tóm tắt nêu rõ benchmark đếm, tách dự đoán bậc nhất theo liều khỏi khoảng cách M0–M2.
- Code availability trỏ tới release v1.47-submission (cần tạo tag khi commit).
