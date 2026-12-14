import os

def parse_gtf(gtf_file):
    genes = {}
    with open(gtf_file, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 9:
                continue
            chrom = parts[0]
            feature = parts[2]
            start = int(parts[3])
            end = int(parts[4])
            attributes = parts[8]
            
            if feature == 'gene':
                gene_id = "Unknown"
                for attr in attributes.split(';'):
                    if attr.strip().startswith('ID='):
                        gene_id = attr.strip().split('=')[1]
                        break
                if chrom not in genes:
                    genes[chrom] = []
                genes[chrom].append((start, end, gene_id))
    return genes

def annotate_vcf(vcf_file, genes_dict):
    print(f"\n{'Хромосома':<10} | {'Позиция':<8} | {'REF':<4} | {'ALT':<4} | {'Ген':<10}")
    print("-" * 55)
    
    with open(vcf_file, 'r', encoding='utf-8') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split('\t')
            if len(parts) < 5:
                continue
            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4]
            
            found_gene = "Intergenic" 
            if chrom in genes_dict:
                for start, end, gene_id in genes_dict[chrom]:
                    if start <= pos <= end:
                        found_gene = gene_id
                        break
            print(f"{chrom:<10} | {pos:<8} | {ref:<4} | {alt:<4} | {found_gene:<10}")

if __name__ == "__main__":
    # Этот код заставляет скрипт искать файлы строго там, где лежит main.py
    current_dir = os.path.dirname(os.path.abspath(__file__))
    
    # Формируем полные пути
    gtf_path = os.path.join(current_dir, "annotation_genes.gff3")
    vcf_path = os.path.join(current_dir, "variants.vcf")
    
    print(f"Папка со скриптом: {current_dir}")
    
    if not os.path.exists(gtf_path):
        print(f"❌ ОШИБКА: Не могу найти файл:\n{gtf_path}")
    elif not os.path.exists(vcf_path):
        print(f"❌ ОШИБКА: Не могу найти файл:\n{vcf_path}")
    else:
        print("✅ Файлы успешно найдены! Начинаю обработку...")
        genes = parse_gtf(gtf_path)
        annotate_vcf(vcf_path, genes)
