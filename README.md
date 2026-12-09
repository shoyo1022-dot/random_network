# 高分子ネットワーク生成・リンク入れ替えプログラム (`run_random`) 説明書

ランダムネットワークおよび 3次元立方格子（2次元平面格子対応）を生成し、リンクの切断・再接続（リワイヤリング）や次数保存ランダム化を行って、単純無向グラフの検証・次数分布・隣接リスト・エッジリストを出力する Fortran プログラムです。

---

## 1. ファイル構成

| ファイル | 役割 |
|---|---|
| `random_network_mod.f90` | ネットワーク生成（ランダム／立方格子／辺間引き）、リンク入れ替え（2種類）、単純グラフ・連結性検証モジュール |
| `adjacency_list_mod.f90` | エッジリストから隣接リストの構築・ソート・表示・ファイル入出力モジュール |
| `laplacian_mod.f90` | グラフラプラシアン行列（組合せ／正規化）の構築および LAPACK (`dsyev`) による固有値・固有ベクトル計算モジュール |
| `run_random.f90` | コマンドライン引数を受け取り、生成・入れ替え・検証・出力を実行するメインプログラム |
| `run_laplacian.f90` | エッジリストを読み込んでグラフラプラシアンの固有値・Fiedler ベクトルを計算・保存するメインプログラム |

---

## 2. コンパイル方法（PowerShell）

Fortran は依存関係上、**モジュール（`adjacency_list_mod.f90`, `random_network_mod.f90`）を先に、メインプログラム（`run_random.f90`）を最後に**指定してコンパイルします。

### 基本のコンパイル（普段使い）
```powershell
gfortran -O2 adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
```

### 高速化ビルド（大規模ネットワーク・本番計算用）
```powershell
gfortran -O3 -march=native adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
```

### デバッグ用ビルド（配列範囲外アクセス・警告チェック）
```powershell
gfortran -O0 -g -Wall -Wextra -fcheck=all -fbacktrace adjacency_list_mod.f90 random_network_mod.f90 run_random.f90 -o run_random.exe
```

### 分割コンパイル（変更したファイルのみ再ビルドしたい場合）
```powershell
gfortran -O2 -c adjacency_list_mod.f90
gfortran -O2 -c random_network_mod.f90
gfortran -O2 -c run_random.f90
gfortran -O2 adjacency_list_mod.o random_network_mod.o run_random.o -o run_random.exe
```

### 中間ファイル・実行ファイルの削除
```powershell
Remove-Item *.o, *.mod, run_random.exe -ErrorAction SilentlyContinue
```

---

## 3. コマンドラインオプション一覧

```powershell
.\run_random.exe [cubic|random] [オプション...]
```

必要なオプションのみを指定すれば、省略した項目は既定値が使われます（オプションの順番は自由です）。

### 3.1 ネットワークの種類

| オプション | 意味 | 既定値 |
|---|---|---|
| `cubic` / `--type cubic` | 格子ネットワーク（3D立方格子／2D平面格子）を生成 | — |
| `random` / `--type random` | 次数上限つきランダムネットワークを生成 | **こちらが既定** |

### 3.2 格子ネットワーク（`cubic`）用オプション

| オプション | 意味 | 既定値 |
|---|---|---|
| `--L <整数>` | `L × L × L` の立方格子にする（例：`--L 10` で 1000 頂点） | `3` |
| `--size <Lx> <Ly> <Lz>` | 縦・横・高さを個別に指定（`Lz = 1` で 2D平面格子） | — |
| `--bc <periodic\|open>` | 境界条件（`periodic`：周期境界、`open`：開放境界） | `periodic` |
| `--bond-p <小数>` | 格子の辺を残す確率 `0.0〜1.0`（例：`0.8` で反応率 80% の網目） | `1.0`（間引きなし） |

### 3.3 ランダムネットワーク（`random`）用オプション

| オプション | 意味 | 既定値 |
|---|---|---|
| `--V <整数>` | 頂点数（架橋点の数、2以上） | `100` |
| `--E <整数>` | 目標の辺数（高分子鎖の本数） | `3*V/2` |
| `--max-deg <整数>` | 最大次数（架橋点の最大官能数） | `4` |
| `--swaps <整数>` | 初期ランダム化（Double-Edge Swap）の試行回数（`-1` で `100*E` 回） | `-1` |

### 3.4 リンク入れ替え（リワイヤリング）用オプション

※ リワイヤリング時は、**次数 1 の頂点側を固定端にして孤立頂点を作らない処理**と、**最終的な連結グラフ（連結成分数 1）の保証**が自動で行われます。

| オプション | 意味 | 既定値 |
|---|---|---|
| `--rewire-p <小数>` | 各辺を確率 `p`（`0.0〜1.0`）で切断し別頂点へ再接続 | `0.0`（しない） |
| `--rewire-n <整数>` | 切断・再接続する辺の**本数**を直接指定（`--rewire-p` より優先） | — |
| `--rewire-max-deg <整数>` | 繋ぎ変え時の最大次数上限 | 初期グラフの最大次数 |
| `--rewire-sigma <小数>` | `cubic` 時のガウス距離重み $\exp(-r^2/(2\sigma^2))$ の幅 $\sigma$（`0` で一様ランダム） | `2.0` |
| `--rewire-seed <整数>` | 繋ぎ変え専用の乱数シード | `--seed` から自動設定 |

### 3.5 乱数・画面表示・ファイル出力オプション

| オプション | 意味 | 既定値 |
|---|---|---|
| `--seed <整数>` | 乱数シード（同じ値で同一のネットワークを再現可能） | 現在時刻 |
| `--print-adj <N\|all\|none>` | 画面に表示する隣接リストの頂点数（`0` も `none` と同じ） | `V <= 30` なら全頂点、それ以外は `10` |
| `--print-before` | 繋ぎ変え**前**の隣接リストも画面に表示する | 表示しない |
| `--edge-out <ファイル名\|none>` | エッジリストの保存先（`none` で保存しない） | 3D/random: `edge_list.txt`、2D平面格子: `edge_list_2D.txt` |
| `--adj-out <ファイル名\|none>` | 隣接リストの保存先（`none` で保存しない） | 3D/random: `adjacency_list.txt`、2D平面格子: `adjacency_list_2D.txt` |
| `-h` / `--help` / `help` | 使い方の一覧を表示して終了 | — |

---

## 4. よく使う実行例

### 例 1：反応率 80% の 3D 立方格子からリンクを 20% 繋ぎ変え、前後を比較する
```powershell
.\run_random.exe cubic --L 10 --bond-p 0.8 --rewire-p 0.2 --seed 42 --print-before
```

### 例 2：2D 平面格子（最大次数 4）を反応率 80% にして 20% 繋ぎ変える
```powershell
.\run_random.exe cubic --size 10 10 1 --bond-p 0.8 --rewire-p 0.2 --seed 42
```

### 例 3：開放境界の 3D 格子で指定本数（10本）だけリンクを入れ替える
```powershell
.\run_random.exe cubic --L 3 --bc open --rewire-n 10 --seed 42 --print-adj all
```

### 例 4：繋ぎ変え時の最大次数上限を 8 まで緩和して試す
```powershell
.\run_random.exe cubic --L 5 --rewire-p 0.2 --rewire-max-deg 8 --seed 42
```

### 例 5：ランダムネットワーク（V=1000, E=2000, 最大次数 6）を生成しファイル名を分けて保存
```powershell
.\run_random.exe --V 1000 --E 2000 --max-deg 6 --rewire-p 0.1 --seed 42 --edge-out net_edge.txt --adj-out net_adj.txt
```

---

## 5. 出力ファイル形式

1. **`edge_list.txt`（エッジリスト）**
   - 1行に1本の辺を `頂点1 頂点2` の形式で出力（計 `E` 行）。
   - Python（`networkx`）や Mathematica などにそのまま読み込めます。
   ```text
   1 2
   1 4
   1 10
   ```

2. **`adjacency_list.txt`（隣接リスト）**
   - 1行に1頂点の次数と隣接頂点番号（昇順）を出力（計 `V` 行）。
   ```text
   vertex 1 (deg=6): 2 3 4 7 10 19
   vertex 2 (deg=6): 1 3 4 5 11 20
   ```

---

## 6. グラフラプラシアン・固有値計算 (`laplacian_mod` / `run_laplacian`)

LAPACK (`dsyev`) を用いて、エッジリストからグラフラプラシアン行列（$L = D - A$ または正規化 $L_{\mathrm{sym}} = I - D^{-1/2} A D^{-1/2}$）を構築し、全固有値（降順）および任意で固有ベクトルを計算できます。

### コンパイル
```powershell
# LAPACK + BLAS でコンパイル
gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -llapack -lblas

# OpenBLAS (マルチスレッド高速版) でコンパイル
gfortran -O2 adjacency_list_mod.f90 laplacian_mod.f90 run_laplacian.f90 -o run_laplacian.exe -lopenblas
```

### オプション一覧

```powershell
.\run_laplacian.exe [edge_file] [オプション...]
```

| オプション | 意味 | 既定値 |
|---|---|---|
| `[edge_file]` / `--in <ファイル名>` | 入力するエッジリストファイル | `edge_list.txt` |
| `--V <整数>` | 頂点数（孤立頂点がありエッジリストの最大頂点番号より大きい場合に指定） | エッジリストの最大頂点番号 |
| `--normalized` | 対称正規化ラプラシアン $I - D^{-1/2} A D^{-1/2}$ を使用 | 通常の $L = D - A$ |
| `--eigvecs` | 固有ベクトルも計算し、最小非ゼロ固有値の残差を検証 | 固有値のみ計算 |
| `--lap-out <ファイル名\|none>` | グラフラプラシアン行列の保存先（`none` で保存しない） | `laplacian.txt` |
| `--out <ファイル名\|none>` | 固有値（降順）の保存先（`none` で保存しない） | `eigenvalues.txt` |
| `--fiedler-out <ファイル名>` | Fiedler ベクトル（最小非ゼロ固有値の固有ベクトル）の保存先 | 保存しない |

### 実行例
```powershell
# 3D エッジリストからグラフラプラシアン (laplacian.txt) と全固有値 (eigenvalues.txt) を出力
.\run_laplacian.exe edge_list.txt

# 2D エッジリストからファイル名を指定して出力
.\run_laplacian.exe edge_list_2D.txt --lap-out laplacian_2D.txt --out eigenvalues_2D.txt

# 対称正規化ラプラシアンで計算 (ラプラシアン出力不要なら --lap-out none)
.\run_laplacian.exe edge_list.txt --normalized --lap-out none

# 固有ベクトルも計算し、Fiedler ベクトル (最小非ゼロ固有値の固有ベクトル) を保存
.\run_laplacian.exe edge_list.txt --fiedler-out fiedler.txt
```

### 出力ファイル形式

1. **`laplacian.txt`（グラフラプラシアン行列）**
   - $V \times V$ 行列を 1 行につき 1 行分、空白区切りで出力（計 `V` 行）。
   - 通常の組合せラプラシアン（$L = D - A$）では**整数形式**、`--normalized` 時は**実数形式**で自動出力します。
   - Mathematica では `Import["laplacian.txt", "Table"]`、Python では `np.loadtxt("laplacian.txt")` で読み込めます。
   ```text
   4 0 0 0 0 -1 -1 ...
   0 3 0 0 0 0 0 -1 ...
   ```

2. **`eigenvalues.txt`（固有値一覧・降順）**
   - 1 行に `モード番号 固有値` の形式で、大きい順（`mode 1` = 最大固有値、`mode V` = ゼロ固有値）に出力（計 `V` 行）。
   ```text
   1  1.0093469321658315E+001
   2  1.0079005324041764E+001
   ...
   1000 -9.7699626200400878E-015
   ```

3. **Fiedler ベクトル（`--fiedler-out` 指定時）**
   - 1 行に `頂点番号 成分値` の形式で出力（計 `V` 行）。
