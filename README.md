# cherenkovdose-lab

Mô hình đồ chơi chính xác (exact toy models) quanh các con số headline
của liều Monte Carlo ghép cặp với photon Cherenkov cục bộ trên CT bệnh
nhân: điều các con số trong abstract tự nó hàm ý, và điều chúng chưa nói.

**English summary:** Exact, standard-library-only toy models around the
headline numbers of arXiv:2612.40047 ("Patient-CT-based Monte Carlo
generation and evaluation of paired dose and local Cherenkov data"):
3D gamma passing (global 3%/3 mm, 10% threshold) for TPS-vs-MC dose and
MC dose-vs-local-Cherenkov counts in a 10 MV prostate and a 6 MV lung
stereotactic arc plan. This lab derives what those numbers alone imply —
failure-rate ratios, a mixture decomposition of the lung full-volume
rate, ceilings imposed by photon-free voxels, the noise budget versus
the 3% gamma criterion, and smallest compatible voxel denominators —
and labels every extra assumption as a toy scenario. No Monte Carlo,
CT, plan or gamma analysis from the paper is reproduced.

## Nguồn số liệu

Chỉ đọc abstract của arXiv:2612.40047, "Patient-CT-based Monte Carlo
generation and evaluation of paired dose and local Cherenkov data"
(Xianghuan He, Changyu Sun, Yao Hao, Robert P. Thomen, Andy N. Wiles,
Gregory B. Biedermann, Brian W. Pogue, Rongxiao Zhang, nộp 23/12/2026).
Bối cảnh: hai kế hoạch vòng cung lập thể không bộ lọc phẳng (tuyến
tiền liệt 10 MV, phổi 6 MV); liều và số photon ghi từ cùng lịch sử hạt
trên lưới liều của hệ lập kế hoạch (TPS); phân phối chuẩn hoá độc lập,
so bằng profile, histogram thể tích vùng và gamma 3D (toàn cục 3%/3 mm,
ngưỡng 10%). Gamma toàn thể tích TPS-so-MC: tuyến tiền liệt 97,39%,
phổi 87,02%. Liều-so-Cherenkov: 99,87% và 63,47%. Riêng ca phổi,
liều-so-Cherenkov đạt 96,36% ở thân trừ phổi, 32,14% trong phổi,
40,40% trong thể tích đích (PTV). Trên ngưỡng liều 10%, 50% voxel phổi
và 24% voxel PTV không ghi photon nào; ô ghi điểm toàn khí nhận liều
nhưng không tạo photon Cherenkov. Trung bình năm mô phỏng phổi (cùng
phase-space, khác seed): sai số chuẩn tương đối voxel trung vị trong
PTV là 1,60% (liều) và 1,79% (photon). Abstract không cho số voxel từng
vùng, kích thước lưới, phân phối liều/photon, hay khoảng tin cậy —
mọi suy luận dưới đây ghi rõ chỗ nào là đồ chơi.

## Phát hiện chính (kiểm chứng bằng test + benchmark)

- **Hai ca đảo ngược nhau.** Tuyến tiền liệt: liều-so-Cherenkov hỏng
  0,13% so TPS-so-MC hỏng 2,61% — tỉ lệ đúng 261/13 ≈ 20,08 lần ít
  hỏng hơn; Cherenkov cục bộ bám liều *tốt hơn* cả TPS bám Monte Carlo.
  Phổi thì ngược: liều-so-Cherenkov hỏng 36,53% so TPS-so-MC 12,98%,
  tỉ lệ 3653/1298 ≈ 2,81 lần nhiều hơn. So chéo hai ca, hỏng
  liều-Cherenkov ở phổi gấp đúng **281 lần** tuyến tiền liệt
  (3653/13), trong khi hỏng TPS-MC chỉ gấp 1298/261 ≈ 4,97 lần —
  không khí phá quan hệ liều–sáng mạnh hơn hẳn nó phá TPS. Thứ tự bền
  với làm tròn hai chữ số thập phân (khoảng làm tròn không chồng).
- **Toàn thể tích phổi là trung bình của hai thế giới.** Đồ chơi phân
  hoạch thân = (thân trừ phổi) + phổi: 63,47 = w·96,36 + (1−w)·32,14
  cho w = 241/494 ≈ 48,79% — gần một nửa voxel được chấm nằm ngoài
  phổi (nếu PTV chồng lấp và ngưỡng cắt như nhau; abstract không cho
  số voxel nên đây là trọng số hàm ý, không phải số đo). Odds ratio
  thân-trừ-phổi so vùng phổi là 628749/11249 ≈ 55,9.
- **Voxel không photon đặt trần cứng.** Đồ chơi cùng tập voxel trên
  ngưỡng: vùng phổi 0,5a + 0,5b = 32,14% (a: voxel có photon đậu
  gamma, b: voxel không photon đậu) nên a + b = 1607/2500 = 64,28% —
  *cả hai* nhóm đều đậu tối đa 64,28%, và nếu voxel không photon
  không bao giờ đậu thì voxel có photon cũng chỉ đậu 64,28%. PTV
  chặt hơn: 0,76a + 0,24b = 40,40% ép a ≤ 101/190 ≈ 53,16% ngay cả
  khi b = 0 — hơn 46% voxel PTV *có* photon vẫn trượt gamma. Census
  lưới bước 5 điểm phần trăm, dung sai 0,5 điểm: chỉ 14/441 cặp
  (a, b) khớp vùng phổi và 5/441 khớp PTV.
- **Ngân sách nhiễu ăn hơn nửa tiêu chí gamma.** RSE trung vị PTV
  1,60% (liều) là 8/15 ≈ 53,3% của tiêu chí liều 3%; photon 1,79%
  là 179/300 ≈ 59,7%. Tỉ lệ RSE đúng 179/160, tỉ lệ phương sai
  ≈ 1,252. Đồ chơi Poisson: số đếm hiệu dụng ~3.906 (liều) và
  ~3.121 (photon). Đây là trung bình *năm* mô phỏng: một mô phỏng
  đơn lẻ có RSE 3,58%/4,00% — riêng nhiễu photon một lần chạy đã
  vượt tiêu chí 3%. Đồ chơi chuẩn độc lập (bỏ qua cứu không gian
  3 mm và tương quan cùng lịch sử hạt): P(|nhiễu| > 3%) ≈ 6,08%
  (liều), 9,37% (photon), 21,15% cho hiệu hai phía (σ = 2,40%) —
  gamma 3%/3 mm ở mức nhiễu này không thể đậu gần 100% chỉ vì nhiễu,
  nên 40,40% ở PTV là tín hiệu vật lý (khí), không phải nhiễu.
- **Mẫu số voxel tối thiểu suy ngược được.** Nếu tỉ lệ in ra là phân
  số voxel thuần làm tròn hai chữ số: 99,87% cần ít nhất 741 voxel
  (740/741), 97,39% cần 115, 87,02% cần 131, 63,47% cần 167, 96,36%
  cần 55, 32,14% cần 28 (9/28), 40,40% cần 99 (40/99). Đây là cận
  dưới, không phải số voxel thật.
- **Thang ý nghĩa đồ chơi.** Wilson tại n = 1.000 voxel độc lập
  (voxel thật tương quan không gian nên chỉ để lấy thang): phổi
  liều-Cherenkov [60,44%; 66,40%], thân-trừ-phổi [95,01%; 97,35%]
  không chồng; cỡ mẫu 80% power phân biệt 63,47% với 87,02% chỉ
  ~52/nhóm, trong khi 99,87% với 97,39% cần ~344/nhóm — gap phổi
  khổng lồ, gap tuyến tiền liệt mới là chỗ cần số voxel lớn.
- **Cứu không gian của gamma.** Dịch 3 mm hấp thụ chênh liều
  3·g với gradient g: g = 1%/mm cứu đúng 3% (bằng tiêu chí liều),
  g = 5%/mm cứu 15%. Vùng phổi gradient thấp nên gần như không có
  cứu không gian — chênh lệch liều–sáng ở đó phải tự đậu bằng tiêu
  chí 3%, điều voxel không photon không làm được. Đồ chơi hai vùng:
  phần liều gửi vào khí f tạo thâm hụt sáng f, nhưng chuẩn hoá độc
  lập xoá f đồng đều; chỉ *tương phản không gian* của f mới phá
  gamma, và f > 3% cục bộ đã đủ vượt tiêu chí liều.

## v0.2.0 — thêm gì

- **Đồ chơi binormal: sigma hàm ý và thang tiêu chí.** Nếu hiệu liều
  chuẩn với SD sigma và đậu đúng khi |hiệu| ≤ 3% (bỏ cứu 3 mm), tỉ lệ
  đậu hàm ý sigma: tuyến tiền liệt liều-Cherenkov 0,93%, thân-trừ-phổi
  1,43%, phổi toàn thể 3,31%, PTV 5,66%, vùng phổi 7,24%. Tiêu chí liều
  cần cho đậu 95% tương ứng 1,83% / 2,81% / 6,49% / 11,09% / 14,19% —
  vùng phổi cần nới tiêu chí gần gấp năm mới đậu 95% trong đồ chơi này;
  siết xuống 2% thì phổi toàn thể còn đậu 45,4%, vùng phổi 21,8%.
- **PTV là hỗn hợp nghiêng hẳn về phía phổi.** Đồ chơi PTV = hỗn hợp
  voxel kiểu-thân (96,36%) và kiểu-phổi (32,14%): trọng số kiểu-thân
  chỉ 413/3211 ≈ 12,86% (khoảng làm tròn [12,85; 12,88]%; trọng số hỗn
  hợp toàn phổi 48,79% có khoảng làm tròn [48,77; 48,80]% — làm tròn
  hai chữ số không làm mờ được các trọng số này).
- **Tương quan nhiễu cùng lịch sử hạt là cứu tinh ẩn.** Nhiễu liều và
  photon đến từ cùng lịch sử hạt nên không độc lập: với RSE trung vị
  1,60/1,79%, muốn P(|hiệu nhiễu| > 3%) ≤ 10/5/1/0,1% cần tương quan
  rho ≥ 0,426/0,597/0,770/0,861 (độc lập cho 21,15%). Gamma đậu cao ở
  vùng mô đặc hàm ý tương quan mạnh thật, không phải nhiễu nhỏ.
- **Voxel không photon là cấu trúc (khí), không phải thống kê.** Nếu
  đếm photon Poisson không trọng số, tỉ lệ 0 là 50/24% hàm ý trung
  bình lambda = ln 2 ≈ 0,693 (phổi) và 1,427 (PTV); nhưng RSE photon
  1,79% hàm ý số đếm hiệu dụng ~3.121, gấp ~2.187 lần lambda PTV. Mô
  hình hai thành phần (phần f khí luôn 0 + phần còn lại Poisson
  lambda ≥ 20): f bằng đúng 50/24% tới 8 chữ số thập phân — gần như
  toàn bộ voxel không photon là khí cấu trúc, và ghi điểm phải là
  ước lượng có trọng số chứ không đếm analog thuần.
- **Chi phí mô phỏng.** RSE trung bình-n giảm theo 1/√n: đưa RSE
  photon 1,79% xuống 1% cần ~16,0 mô phỏng (liều 1,60% cần 12,8),
  xuống 0,5% cần 64,1 (liều 51,2) — gấp hơn ba lần công hiện tại chỉ
  để chạm 1%.
- **Vật lý ngưỡng Cherenkov (kiến thức chung, không từ abstract).**
  Electron phát Cherenkov khi beta > 1/n: nước (n = 1,33) ngưỡng động
  năng ~264 keV, mô (n = 1,40) ~219 keV, nhưng không khí
  (n = 1,000293) ngưỡng ~20,6 MeV — cao hơn năng lượng electron chùm
  6/10 MV tạo ra, nên voxel khí tối thật chứ không mờ. Hệ số Frank–Tamm
  tại beta = 1: nước 0,4347, mô 0,4898, khí 0,0006.
- **Độ nhạy ngưỡng liều 10%.** Đồ chơi hạ ngưỡng thêm vỏ voxel bằng
  alpha lần số hiện tại đậu với tỉ lệ q: alpha = 1, q = 32,14% kéo
  đậu toàn phổi 63,47% xuống 47,81%; alpha = 0,5, q = 0 kéo xuống
  42,31% — con số headline phụ thuộc mạnh vào ngưỡng cắt.

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 29 test
python3 -m benchmarks.bench                # 14 bảng số
```

Thư viện chuẩn thuần, số học chính xác bằng `Fraction` ở mọi chỗ có thể.

## Giới hạn

Chỉ abstract: không tái lập Monte Carlo/Geant4, CT, kế hoạch, lưới
liều hay phân tích gamma gốc. Trọng số hỗn hợp, trần voxel-không-photon,
số đếm hiệu dụng, xác suất vượt nhiễu, Wilson/cỡ mẫu đều là đồ chơi
với giả định ghi rõ từng chỗ (phân hoạch vùng, cùng tập voxel trên
ngưỡng, Poisson, chuẩn độc lập, voxel độc lập). Muốn kiểm chứng thật
cần toàn văn: số voxel từng vùng, kích thước ô lưới, phân phối
liều/photon và gamma theo vùng cho cả hai phép so.
