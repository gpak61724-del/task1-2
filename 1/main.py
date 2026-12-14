import os

def parse_fasta(filepath):
    """
    Читает FASTA файл и возвращает словарь {имя_последовательности: последовательность}
    """
    sequences = {}
    current_header = ""
    
    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith('>'):
                # Убираем '>' и берем имя до первого пробела
                current_header = line[1:].split()[0]
                sequences[current_header] = ""
            else:
                sequences[current_header] += line.upper()
                
    return sequences

def calculate_gc_content(seq):
    """Считает GC-состав в процентах"""
    g_count = seq.count('G')
    c_count = seq.count('C')
    if len(seq) == 0:
        return 0
    return ((g_count + c_count) / len(seq)) * 100

def compare_sequences(seq1, seq2, name1, name2):
    """
    Сравнивает две последовательности, находит различия и считает идентичность
    """
    matches = 0
    mismatches = []
    
    # Берем минимальную длину, чтобы избежать ошибок, если длины разные
    min_len = min(len(seq1), len(seq2))
    
    for i in range(min_len):
        if seq1[i] == seq2[i]:
            matches += 1
        else:
            # Запоминаем позицию (индексация с 1, как в биологии) и сами буквы
            mismatches.append((i + 1, seq1[i], seq2[i]))
            
    identity_percent = (matches / min_len) * 100 if min_len > 0 else 0
    
    print("-" * 60)
    print(f"Сравнение: {name1} vs {name2}")
    print(f"Длина {name1}: {len(seq1)} п.н.")
    print(f"Длина {name2}: {len(seq2)} п.н.")
    print(f"GC-состав {name1}: {calculate_gc_content(seq1):.2f}%")
    print(f"GC-состав {name2}: {calculate_gc_content(seq2):.2f}%")
    print(f"Процент сходства (идентичность): {identity_percent:.2f}%")
    print(f"Количество различий (SNP): {len(mismatches)}")
    print("-" * 60)
    
    if mismatches:
        print("Список различий (Позиция | " + name1 + " | " + name2 + "):")
        for pos, base1, base2 in mismatches:
            print(f"  {pos:<5} |    {base1}    |    {base2}")
    else:
        print("Последовательности абсолютно идентичны.")
    print("-" * 60)

if __name__ == "__main__":
    # Определяем путь к папке, где лежит скрипт
    current_dir = os.path.dirname(os.path.abspath(__file__))
    fasta_path = os.path.join(current_dir, "cytb_pair.fa")
    
    print(f"Папка со скриптом: {current_dir}\n")
    
    if not os.path.exists(fasta_path):
        print(f"❌ ОШИБКА: Файл не найден по пути:\n{fasta_path}")
        print("Убедитесь, что файл 'cytb_pair.fa' лежит в той же папке, что и main.py")
    else:
        print("✅ Файл найден. Начинаю обработку...")
        
        # Читаем данные
        sequences = parse_fasta(fasta_path)
        
        # Проверяем, что в файле ровно 2 последовательности
        if len(sequences) == 2:
            names = list(sequences.keys())
            seqs = list(sequences.values())
            
            # Сравниваем
            compare_sequences(seqs[0], seqs[1], names[0], names[1])
        else:
            print(f"⚠️ В файле найдено {len(sequences)} последовательностей. Ожидалось 2.")
            for name, seq in sequences.items():
                print(f"- {name}: длина {len(seq)} п.н., GC: {calculate_gc_content(seq):.2f}%")