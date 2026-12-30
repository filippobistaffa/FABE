folder=parsed
mkdir -p $folder

# WCSP
task=wcsp

dataset=spot5
python3 parse_results.py --log-dir wcsp-log/ --no-quantization \
    --prefix '\d' -o $folder/$task-$dataset.csv --latex $folder/$task-$dataset.tex --stats $folder/$task-$dataset.stats \
    --show-memory

dataset=iscas89
python3 parse_results.py --log-dir wcsp-log/ --no-quantization \
    --prefix '[sc]' -o $folder/$task-$dataset.csv --latex $folder/$task-$dataset.tex --stats $folder/$task-$dataset.stats \
    --show-memory

dataset=mastermind
python3 parse_results.py --log-dir wcsp-log/ --no-quantization \
    --prefix $dataset -o $folder/$task-$dataset.csv --latex $folder/$task-$dataset.tex --stats $folder/$task-$dataset.stats \
    --show-memory

cat $folder/$task-spot5.csv > $folder/$task.csv
tail -n +2 $folder/$task-iscas89.csv >> $folder/$task.csv
tail -n +2 $folder/$task-mastermind.csv >> $folder/$task.csv
cat $folder/$task-spot5.tex $folder/$task-iscas89.tex $folder/$task-mastermind.tex > $folder/$task.tex

exit

# (M)MAP
task=mmap

for dataset in pdb pedigree
do
    python3 parse_results.py --log-dir mmap-log/ --hardness map easy hard \
         --prefix $dataset -o $folder/$task-$dataset.csv --latex $folder/$task-$dataset.tex \
         --show-memory
    python3 parse_results.py --log-dir mmap-log/ --hardness map \
         --prefix $dataset --stats $folder/map-$dataset.stats \
         --show-memory
    python3 parse_results.py --log-dir mmap-log/ --hardness easy hard --algorithms fabe aolib \
         --prefix $dataset --stats $folder/mmap-$dataset.stats \
         --show-memory
done

dataset=grid
python3 parse_results.py --log-dir mmap-log/ --hardness map easy hard \
     --prefix '[(50)(75)(90)]' -o $folder/$task-$dataset.csv --latex $folder/$task-$dataset.tex \
     --show-memory
python3 parse_results.py --log-dir mmap-log/ --hardness map \
     --prefix '[(50)(75)(90)]' --stats $folder/map-$dataset.stats \
     --show-memory
python3 parse_results.py --log-dir mmap-log/ --hardness easy hard --algorithms fabe aolib \
     --prefix '[(50)(75)(90)]' --stats $folder/mmap-$dataset.stats \
     --show-memory

dataset=sg
python3 parse_results.py --log-dir mmap-log/ --algorithms fabe aolib \
    --prefix $dataset -o $folder/$task-$dataset.csv --latex $folder/$task-$dataset.tex --stats $folder/$task-$dataset.stats \
    --show-memory
