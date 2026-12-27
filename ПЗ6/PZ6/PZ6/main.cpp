#include <complex>
#include <iomanip>
#include <vector>
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <numbers>
#include <fstream>
#include <filesystem>
using namespace std;

// метод осуществления дискретного преобразования фурье
void DFT(const vector<complex<double> > &data, vector<complex<double> > &res){
    int N = data.size();
    res.clear();
    res.resize(N);

    complex<double> sum(0.0, 0.0);
    complex<double> exp;

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            exp.real(cos(-2 * numbers::pi * i * j / double(N)));
            exp.imag(sin(-2 * numbers::pi * i * j / double(N)));
            sum += data.at(j) * exp;
        }
        res.at(i) = sum;
        sum.real(0.0);
        sum.imag(0.0);
    }

}

// метод осуществления обратного дискретного преобразования фурье
void IDFT(const vector<complex<double> > &data, vector<complex<double> > &res){
    int N = data.size();
    res.clear();
    res.resize(N);

    complex<double> sum(0.0, 0.0);
    complex<double> exp;

    for (int i = 0; i < N; i++) {
        for (int j = 0; j < N; j++) {
            exp.real(cos(2 * numbers::pi * i * j / double(N)));
            exp.imag(sin(2 * numbers::pi * i * j / double(N)));
            sum += data.at(j) * (1.0 / N) * exp;
        }
        res.at(i) = sum;
        sum.real(0.0);
        sum.imag(0.0);
    }

}

// метод осущетсвления быстрого преобразования Фурье
void FFT(const vector<complex<double> > &data, vector<complex<double> > &res) {

    int N = data.size();

    // проверяем, что N является степенью двойки
    if (N == 0 || (N & (N - 1)) != 0)
        throw invalid_argument("N не является степенью 2");

    res = data;

    // битовая инверсия индексов для последовательного применения итерации FFT
    for (int i = 1, j = 0; i < N; i++) {

        int bit = N >> 1;

        while (j & bit) {
            j ^= bit;
            bit >>= 1;
        }

        j ^= bit;

        if (i < j)
            swap(res[i], res[j]);
    }

    // последовательное объединение преобразований
    // восстанавливаем вектор компонент после преобразования Фурье
    for (int len = 2; len <= N; len <<= 1) {

        int M = len >> 1;

        double angle = -2.0 * numbers::pi / double(len);

        complex<double> exp(cos(angle), sin(angle));

        for (int i = 0; i < N; i += len) {

            complex<double> w(1.0, 0.0);

            for (int j = 0; j < M; j++) {

                complex<double> u = res[i + j];
                complex<double> v = w * res[i + j + M];

                res[i + j] = u + v;
                res[i + j + M] = u - v;

                w *= exp;
            }
        }
    }
}

// метод осуществления обратного быстрого преобразования Фурье
void IFFT(const vector<complex<double> > &data, vector<complex<double> > &res) {

    int N = data.size();

    FFT(data, res);

    reverse(res.begin() + 1, res.end());

    for (int i = 0; i < N; i++)
        res[i] /= double(N);
}

int main(int argc, const char *argv[]) {

    // параметры из варианта №3
    int n = 10;
    int N = 1 << n; // используем битовый сдвиг для возведения в степень

    double A = 2.05;
    double B = 0.18;
    int w1 = 2;
    int w2 = 188;
    double phi = numbers::pi / 6.0;

    int iterations = 100;
    double eps = 1e-8;

    vector<complex<double> > data(N);
    vector<complex<double> > data_two(N);
    vector<complex<double> > res_FFT_two(N);
    vector<complex<double> > resDFT(N);
    vector<complex<double> > resFFT(N);
    vector<complex<double> > filtr(N);
    vector<complex<double> > rest(N);

    // формируем зашумленный сигнал по параметрам из варианта
    for (int i = 0; i < N; i++) {

        double signal_one = A * cos(2.0 * numbers::pi * w1 * i / N + phi);
        double signal_two = B * cos(2.0 * numbers::pi * w2 * i / N);

        data[i] = complex<double>(signal_one + signal_two, 0.0);
    }

    // замер времени DFT
    auto startDFT = chrono::steady_clock::now();

    for (int i = 0; i < iterations; i++) {
        DFT(data, resDFT);
    }

    auto endDFT = chrono::steady_clock::now();

    double timeDFT = chrono::duration<double, milli>(
        endDFT - startDFT
        ).count();

    // замер времени FFT
    auto startFFT = chrono::steady_clock::now();

    for (int i = 0; i < iterations; i++) {
        FFT(data, resFFT);
    }

    auto endFFT = chrono::steady_clock::now();

    double timeFFT = chrono::duration<double, milli>(
        endFFT - startFFT
        ).count();

    // вывод результатов
    cout << fixed << setprecision(6);

    cout << "Количество отсчетов: " << N << endl;
    cout << "Количество прогонов: " << iterations << endl;

    cout << "\nDFT" << endl;
    cout << "Среднее время: " << timeDFT / iterations << " мс" << endl;

    cout << "\nFFT" << endl;
    cout << "Среднее время: " << timeFFT / iterations << " мс" << endl;


    cout << fixed << setprecision(6);

    // вывод таблицы характеристик
    cout << "\nХарактеристики сигнала\n" << endl;

    cout << setw(8) << "m"
         << setw(16) << "Re(z)"
         << setw(16) << "Re(Z)"
         << setw(16) << "Im(Z)"
         << setw(16) << "|Z|"
         << setw(16) << "Phase"
         << endl;

    cout << string(88, '-') << endl;

    for (int m = 0; m < N; m++) {

        double amplitude = abs(resFFT[m]);

        if (amplitude < eps)
            continue;

        double reZ = resFFT[m].real();
        double imZ = resFFT[m].imag();

        if (abs(reZ) < eps)
            reZ = 0.0;

        if (abs(imZ) < eps)
            imZ = 0.0;

        double phase = atan2(imZ, reZ);

        cout << setw(8) << m
             << setw(16) << data[m].real()
             << setw(16) << reZ
             << setw(16) << imZ
             << setw(16) << amplitude
             << setw(16) << phase
             << endl;
    }


    // осуществим удаление высокочастотных компонент

    filtr = resFFT;

    cout << "\nШумовые компоненты:" << endl;

    cout << "m = " << w2
         << ", амплитуда = " << abs(filtr[w2]) << endl;

    cout << "m = " << N - w2
         << ", амплитуда = " << abs(filtr[N - w2]) << endl;

    // обнуление коэффициентов шумовых компонент сигнала
    filtr[w2] = 0.0;
    filtr[N - w2] = 0.0;


    // вычислим FFT от модифицированного результата
    IFFT(filtr, rest);


    // сохранение результатов
    ofstream file(filesystem::path(__FILE__).parent_path() / "signal1.csv");

    if (!file) {
        cerr << "Ошибка открытия signal1.csv" << endl;
        return EXIT_FAILURE;
    }

    file << setprecision(15);
    file << "n;Original;Filtred\n";

    for (int j = 0; j < N; j++) {

        file << j << ";"
             << data[j].real() << ";"
             << rest[j].real() << "\n";
    }

    file.close();
    
    double signal;

    // формируем сигнал пункта 6
    for (int i = 0; i < N; i++) {
        
        if ((i >= 0 && i < (N / 4)) || (i > (N / 2) && i <= (3 * N / 4))) {
            signal = 0;
        }else  {
            signal = A + B * cos(2.0 * numbers::pi * w2 * i / N);
        }

        data_two[i] = complex<double>(signal, 0.0);
    }
    
    FFT(data_two,res_FFT_two);
    
    cout << fixed << setprecision(6);

    // вывод таблицы характеристик
    cout << "\nХарактеристики сигнала\n" << endl;

    cout << setw(8) << "m"
         << setw(16) << "Re(z)"
         << setw(16) << "Re(Z)"
         << setw(16) << "Im(Z)"
         << setw(16) << "|Z|"
         << setw(16) << "Phase"
         << endl;

    cout << string(88, '-') << endl;

    for (int m = 0; m < N; m++) {

        double amplitude = abs(res_FFT_two[m]);

        if (amplitude < eps)
            continue;

        double reZ = res_FFT_two[m].real();
        double imZ = res_FFT_two[m].imag();

        if (abs(reZ) < eps)
            reZ = 0.0;

        if (abs(imZ) < eps)
            imZ = 0.0;

        double phase = atan2(imZ, reZ);

        cout << setw(8) << m
             << setw(16) << data_two[m].real()
             << setw(16) << reZ
             << setw(16) << imZ
             << setw(16) << amplitude
             << setw(16) << phase
             << endl;
    }
    
    

    return EXIT_SUCCESS;
}
