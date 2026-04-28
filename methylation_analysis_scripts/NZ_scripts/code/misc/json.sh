dir=/home/nchai/NiuzhengChai/pure-target/output/interruption_check

touch /home/nchai/NiuzhengChai/pure-target/output/interruption_check/matched_zmws_metrics.txt

# pigz -cd ${dir}/metrics.json.gz > ${dir}/tmp.metrics.json
 
while read p;
    do
        
        echo ${p}
        zmw=$(echo ${p} | cut --complement -f 3 -d "/")
        grep -w "${zmw}" -B 12 ${dir}/tmp.metrics.json >> ${dir}/matched_zmws_metrics.txt
    
    done < ${dir}/selected_matched_zmws.txt

