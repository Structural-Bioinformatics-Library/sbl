#Remove old output file
rm -rf words_with_count.txt

#For each input application, take all the words in its user manual
for var in "$@"
do
    cat $SBL_DIR/Applications/${var}/doc/SBL/${var}/UserManual.dox >> tmp_cloud_of_words.txt
done

#Remove all special characters by white spaces, and take lower case for every body
cat tmp_cloud_of_words.txt | tr -c '[:alnum:][:blank:]\n\r' '\ ' | tr '[:upper:]' '[:lower:]' > tmp_lines.txt

#Make one word per line
while read p; do
    echo ${p} | xargs -n1 >> tmp_words.txt
done < tmp_lines.txt

#Sort and unique all words
sort -u -b tmp_words.txt -o tmp_sorted_words.txt

#For each unique word, find the number of occurences in the original file, and print into the format "word:num"
while read p; do
    [ -z "$p" ] && continue
    a=$(echo "$p" | wc -c)
    [ "$a" -lt 5 ] && continue
    grep -i -c $p tmp_cloud_of_words.txt | sed "s/\(.*\)/${p}:\1/" >> words_with_count.txt
done < tmp_sorted_words.txt

#Clean temporary files
rm -rf tmp_cloud_of_words.txt tmp_lines.txt tmp_words.txt tmp_sorted_words.txt

