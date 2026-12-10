# mmvt: soft-wall MMVT (Markovian Milestoning with Voronoi Tessellation)

`fanatra mmvt` は、各ボロノイセルに soft-wall (flat-bottom + half-harmonic wall) で
閉じ込めた MD の CV 時系列から、Markovian milestoning の統計量を計算するプログラムです。
IEPDYN とは独立に実装されており、共通ライブラリ (`f90/lib` の util/const/input/output/cv)
のみを使用します。外部数値ライブラリ (MKL/OpenBLAS) は不要です。

参考文献
- E. Vanden-Eijnden, M. Venturoli, J. Chem. Phys. 130, 194101 (2009)
- L. Maragliano, E. Vanden-Eijnden, B. Roux, J. Chem. Theory Comput. 5, 2589 (2009)
- D. Ray, S. E. Stone, I. Andricioaei, J. Chem. Theory Comput. 18, 79 (2022) (M-WEM)

## 1. 理論

セル $\alpha$ に閉じ込めた軌跡 (全長 $T_\alpha$, セル外の部分は捨てる) から以下を数えます。

| 量 | 意味 |
|---|---|
| $N_{\alpha,\beta}$ | セル $\alpha$ から境界 $\alpha|\beta$ への衝突回数 (セル外へ出た回数) |
| $N^\alpha_{ij}$ | 最後に訪れたマイルストーンが $i$ の状態で、別のマイルストーン $j$ に衝突した回数 |
| $R^\alpha_i$ | 最後に訪れたマイルストーンが $i$ である間にセル内で過ごした時間 |
| $K^\alpha_{ij}(t)$ | $i\to j$ の初通過時間ヒストグラム (セル内時間で計測; `t_range > 0` のとき) |

マイルストーンは隣接セルの組 $(\alpha,\beta)$ で表します。

セル確率 $\pi_\alpha$ は

$$
k_{\alpha\beta}=\frac{N_{\alpha,\beta}}{T_\alpha},\qquad
\sum_{\beta\neq\alpha}\pi_\beta k_{\beta\alpha}=\pi_\alpha\sum_{\beta\neq\alpha}k_{\alpha\beta},\qquad
\sum_\alpha \pi_\alpha = 1
$$

を(サンプルされたセルのみで)直接解いて求めます。マイルストーン間の量は

$$
N_{ij}=\sum_\alpha \frac{\pi_\alpha}{T_\alpha}N^\alpha_{ij},\qquad
R_i=\sum_\alpha \frac{\pi_\alpha}{T_\alpha}R^\alpha_{i},\qquad
Q_{ij}=\frac{N_{ij}}{R_i}\ (i\neq j),\qquad Q_{ii}=-\sum_{j\neq i}Q_{ij}
$$

で、unbound マイルストーンを吸収端とした $\hat{Q}\boldsymbol{\tau}=-\mathbf{1}$ から MFPT を求め、
$k_\mathrm{off}=1/\tau_\mathrm{bound}$ とします。

### 結合速度定数 $k_\mathrm{on}$

いずれも $k_D=4\pi D r_b\,\alpha$（b マイルストーンへの拡散到達速度）を基本とします。
$D$ は相対拡散係数 ($D_A+D_B$) [cm$^2$ s$^{-1}$]、$\alpha$ は `surface_coverage`（b マイルストーンが
球面 $4\pi r_b^2$ に占める割合、既定 1.0）です。b より外側は自由拡散（PMF が平坦、$D$ 一定）を仮定します。

`kon_type = "NAM"`（既定）：Northrup–Allison–McCammon 型（MMVT-SEEKR と同じ定式化で、外側の BD を解析式で置換）

$$
k_\mathrm{on}=k_D\,P_\mathrm{bind}
$$

$P_\mathrm{bind}$ は b から出発して bound マイルストーンに到達する確率で、遷移核 $K_{ij}$ から求めます。
q マイルストーン ($r_q>r_b$) に達した軌跡は確率 $r_b/r_q$ で b に戻り、それ以外は無限遠へ逃げるとします。

`kon_type = "CK"`：Collins–Kimball 型（拡散と反応の直列抵抗）

$$
\frac{1}{k_\mathrm{on}}=\frac{1}{k_D}+\frac{1}{\kappa},\qquad
\kappa=\frac{N_{b,\mathrm{in}}\,\varphi_\mathrm{in}}{\rho_b},\qquad
\rho_b=\frac{\pi_c}{V_c}
$$

- $N_{b,\mathrm{in}}$：$\pi$ で重み付けした b → inner の遷移回数（単位時間あたり、平衡状態）
- $\varphi_\mathrm{in}$：inner から出発して、b に戻る前に bound に到達する確率（bound と b を吸収端とする committor）
- $\rho_b$：inner と b の間のセル $c$ の体積あたりの存在確率（$g(r)\approx1$ を仮定）。$V_c$ は 1D では球殻体積、
  `ndim > 1` では `v_inner_cell` で与えます。

$\kappa$ は平衡の反応流束から求めた固有反応速度で、$\kappa\approx K_\mathrm{eq}/\tau_{\mathrm{bound}\to b}$ を満たします。
拡散律速（$\kappa\gg k_D$）では $k_\mathrm{on}\to k_D$、反応律速では $k_\mathrm{on}\to\kappa$ となります。
q マイルストーンを使わず、b の選び方への依存が小さいのが特徴です。

`kon_type = "SMOL"`：M-WEM 論文の式 (22)

$$
k_\mathrm{on}=k_D\,K_{b,\mathrm{in}}
$$

b のすぐ内側を完全吸収境界（Smoluchowski 境界条件）とみなす近似に相当し、内側に入った後に結合せず戻る過程を
無視します。結合の手前に障壁がある系では大きく過大評価します（拡散律速の系向け）。
旧名の `"MWEM"` も `"SMOL"` として受け付けます。

$k_\mathrm{on}$ は M$^{-1}$ s$^{-1}$ で出力され、あわせて $K_b=k_\mathrm{on}/k_\mathrm{off}$, $\Delta G_\mathrm{bind}=k_BT\ln(k_\mathrm{off}/k_\mathrm{on})$ (1 M 標準状態) も出力します。

## 2. 使い方 (IEPDYN と同じ流れ)

セル定義の例 (`&state` は IEPDYN と同じ書式。最後の weight 列はあってもなくてもよく、無視されます):

```
&state
 0.0   2.0      ! cell 1 (bound 側。データなしでもよい)
 2.0   3.5      ! cell 2
 3.5   4.0      ! cell 3
 4.0   1.0d10   ! cell 4 (外側。データなしでもよい)
/
```

この場合マイルストーンは (1-2) at r=2.0, (2-3) at r=3.5, (3-4) at r=4.0 になります。
セル外への飛び出しを「マイルストーンへの衝突」として数えるため、シミュレーションした
セルの外側にも (データのない) セルを定義してください。

### Step 1: 各時系列から `*.mmvthist` を作る

`cvlist_generator.py` と `split_list.py` で作った `XXXX.flist` / `XXXX.funp` をそのまま使えます
(`f_unperturbed_id` の 1 列目 = セル ID のみ使用、2 列目は無視)。

```bash
for i in {0002..0003}; do
  for f in `ls $i/*.flist`; do
    num=`basename $f .flist`
cat << EOF > $i/run${num}.inp
&input_param
  flist_cv         = "$i/${num}.flist"
  f_unperturbed_id = "$i/${num}.funp"
/
&output_param
  fhead = "$i/run${num}"
/
&option_param
  input_type       = "TIMESERIES"
  output_histogram = .true.
  nstate           = 4
  ndim             = 1
  dt               = 2e-05
  t_range          = 1.0      ! time-resolved kernel (省略可)
/
&state
  0.0  2.0
  2.0  3.5
  3.5  4.0
  4.0  1.0d10
/
EOF
    fanatra mmvt $i/run${num}.inp >& $i/run${num}.out
  done
done
```

`output_histogram = .true.` かつ `input_type = "TIMESERIES"` のときは、ヒストグラムを書いて終了します。
1 ファイルに `#SPLIT` 区切りで複数の軌跡が入っていても構いません (IEPDYN と同じ)。

### Step 2: `*.mmvthist` をまとめて解析

```bash
ls 000?/*.mmvthist > mmvthist.list

cat << EOF > rate.inp
&input_param
  flist_cv = "mmvthist.list"
/
&output_param
  fhead = "rate/out"
/
&option_param
  input_type         = "HISTOGRAM"
  nstate             = 4
  ndim               = 1
  dt                 = 2e-05
  t_range            = 1.0
  time_unit          = "US"         ! dt の単位
  length_unit        = "ANGSTROM"   ! CV の単位
  temperature        = 300.0
  bound_milestones   = 1 2          ! (1D では省略時: 最内側)
  unbound_milestones = 3 4          ! (1D では省略時: 最外側)
  diffusion_coef     = 1.5e-5       ! 相対拡散係数 [cm^2/s]
  kon_type           = "NAM"
  b_milestone        = 2 3          ! (1D では省略時: 外から2番目)
  q_milestone        = 3 4          ! (1D では省略時: 最外側)
/
&state
  0.0  2.0
  2.0  3.5
  3.5  4.0
  4.0  1.0d10
/
EOF
mkdir -p rate
fanatra mmvt rate.inp
```

HISTOGRAM モードで `output_histogram = .true.` とすると、統合した `<fhead>.mmvthist` も
書き出します (さらに後で他のファイルと統合可能)。

## 3. パラメータ (`&option_param`)

| パラメータ | 既定値 | 説明 |
|---|---|---|
| `input_type` | `"TIMESERIES"` | `TIMESERIES` (CV 時系列) / `HISTOGRAM` (`*.mmvthist`) |
| `output_histogram` | `.false.` | `<fhead>.mmvthist` を出力 (TIMESERIES ではその後終了) |
| `f_unperturbed_id` | – | 各 CV ファイルのセル ID (1 列目)。IEPDYN と同じく `&input_param` で指定 |
| `unperturbed_id` | – | 全 CV ファイル共通のセル ID (`f_unperturbed_id` の代わり) |
| `nstate` | 必須 | セル数 |
| `ndim` | 1 | CV 次元 |
| `dt` | 必須 | CV レコードの時間間隔 |
| `t_sparse` | `dt` | 集計に使うレコード間隔 |
| `t_range` | -1 | 時間分解カーネル $K_{ij}(t)$ の範囲 (≤0 で計算しない) |
| `time_unit` | `"PS"` | `FS, PS, NS, US, MS, S` ($k_\mathrm{off}$ を s$^{-1}$ に換算) |
| `length_unit` | `"ANGSTROM"` | `ANGSTROM, NM` ($k_\mathrm{on}$ の換算) |
| `temperature` | 298.0 | 温度 [K] |
| `calc_rate` | `.true.` | MFPT・committor・$k_\mathrm{off}$・$k_\mathrm{on}$ を計算 |
| `bound_milestones` | 1D: 最内側 | bound マイルストーン (セル ID の組を並べる。MFPT の始点は最初の組) |
| `unbound_milestones` | 1D: 最外側 | unbound マイルストーン (吸収端) |
| `diffusion_coef` | -1 | 相対拡散係数 [cm$^2$/s]。>0 のとき $k_\mathrm{on}$ を計算 |
| `kon_type` | `"NAM"` | `NAM` / `CK` / `SMOL`（旧 `MWEM`） |
| `b_milestone` | 1D: 外から 2 番目 | b-surface（NAM, CK, SMOL 共通） |
| `q_milestone` | 1D: 最外側 | q-surface (NAM) |
| `inner_milestone` | 1D: b の一つ内側 | SMOL, CK 用 |
| `v_inner_cell` | 1D: 球殻体積 | CK: inner と b の間のセルの体積 [`length_unit`$^3$]（`ndim > 1` で必須） |
| `r_b`, `r_q` | 1D: `&state` から | b, q の半径 (`ndim > 1` では指定必須) |
| `surface_coverage` | 1.0 | M-WEM の被覆率 $\alpha$ |
| `radial_pmf` | `.false.` | 1D で $-k_BT\ln(\pi_\alpha/V_\alpha)$ ($V_\alpha$: 球殻体積) も出力 |
| `max_neighbors` | 10 | 1 セルあたりの隣接セル数の上限 |

## 4. 出力ファイル

| ファイル | 内容 |
|---|---|
| `<fhead>.mmvthist` | 生の統計量 (加算可能) |
| `<fhead>.pi` | セル確率 $\pi_\alpha$, $G_\alpha=-k_BT\ln\pi_\alpha$ [kcal/mol] |
| `<fhead>.milestone` | マイルストーン一覧 (ID, セル組, 位置, $R_i$, $\sum_j N_{ij}$) |
| `<fhead>.Nij` | $N_{ij}$, $Q_{ij}$, $K_{ij}$ |
| `<fhead>.Qmat`, `<fhead>.Kmat` | レート行列 $Q$, 遷移核 $K$ (行列形式) |
| `<fhead>.kt` | 時間分解カーネル $K_{ij}(t)$ (`t_range > 0`) |
| `<fhead>.mfpt` | 各マイルストーンから unbound への MFPT と committor |
| `<fhead>.rate` | MFPT, $k_\mathrm{off}$, $k_\mathrm{on}$, $K_b$, $\Delta G_\mathrm{bind}$ のまとめ |

## 5. 注意

- 境界への衝突は「セル内のレコード → セル外のレコード」の変化で判定します。記録間隔
  (`dt × t_sparse`) が粗いと再衝突の見落としや通過時刻の遅れが生じ、特に MFPT がやや
  過大評価されます。CV はなるべく細かく出力してください。
- セル外にいる時間は $T_\alpha$, $R_i$ のいずれにも含めません。
- 最初のマイルストーン衝突より前の時間は $T_\alpha$ には含めますが $R_i$ には含めません。
  軌跡末尾 (最後の衝突以降) の時間は $R_i$ に含めます。
